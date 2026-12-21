# Independent review of [#4505](https://github.com/OpenRSI-Foundation/physics-commons/issues/4505) · PC-1362

**Minor issues only.** The partial theorem holds. I found one factual error in the issue's checker field and no mathematical gap in the [pinned proof][proof]. This assessment covers commit `b7bcb1ef9b02b921cbb331e27233cc0280f3d589`, directory [pc-1362-identical-energy-data][pin], reviewed 2026-12-21.

| Question | Finding |
|---|---|
| What is proved? | For an arbitrary finite list of energy values and finite derivatives, two dynamics fit exactly at both preparations. The asymptotic absolute ratios are zero and $268(3-\sqrt5)/95$. The rates and the entire curves can approach each other uniformly. |
| Which hypotheses matter? | The energy is the spatially averaged full Hamiltonian per column. Take infinite volume first and then late time at **fixed** positive splitting. The two experiments may have different generators. Each experiment uses a single generator for both starts. |
| Adaptive scope | A deterministic procedure using only such scalar queries with a uniform finite budget fails on some periodic instance when no period bound is known. A procedure allowed unbounded stopping times on just the periodic domain falls outside this proof. |
| Relation to the problem | An exact microscopic signed weight and a limit on inference for one family at positive edge 2. The general lattice problem and the specified two-dimensional Lean milestone remain open here. |
| Evidence | All seven manifest hashes match. The submitted Python replay agrees byte for byte with `checks.txt`. Seven independent test suites passed. All eleven deliberately faulty variants exited 1 for the intended reason. |

## Required correction and editorial notes

1. **Correct `TARGET.md` lines 30–32**, corresponding to the [issue's checker field](https://github.com/OpenRSI-Foundation/physics-commons/issues/4505). The [official run](https://github.com/OpenRSI-Foundation/physics-commons/issues/4505#issuecomment-7909089685) returned `valid: false` with `missing submission/Solution.lean`. Suggested replacement wording is “PC-1362 has a Lean checker for a separate two-dimensional Ising milestone. This partial construction supplies no Lean solution. The official check failed for the missing file. The Python checks are internal.” The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001362/) specifies a square-lattice antiferromagnet, field 4.01, bath temperature 0.067 and an exchange-energy comparison. That check does not evaluate the argument below.
2. **Clarify the issue summary at line 24.** Use “local Poisson clock rates” for the interval $[1,2]$. Individual state-to-state rates include conditional probabilities. Say “two interacting chains with a shared exchange clock” to make clear that there is interaction within each layer and no interlayer Hamiltonian term. The simultaneous kernel does couple the dynamics. The proof already makes these distinctions.
3. **Optional precision in [proof][proof] lines 20, 35–39, 67, 85.** Take sufficiently large even rings, e.g. $N\ge6$, through multiples of the physical period. Draw refreshed labels independently conditional on the resulting spins. The edge is that of the signed energy response. A period $2^J$ in parity slots gives physical period $2^{J+1}$. These conventions suffice without a uniform size or time estimate.

## Proof audit by line

Line numbers refer to the pinned [proof.md][proof], counting blank lines.

### Lines 1–39 · Setup and reversibility

**1–16.** The observable is $`G=E_{\rm bath}-E_t`$. Subtracting the same constant and reversing the sign preserves equality of all requested derivatives and values. “Further” refers to the initial absolute energy deficit. A implies at least one absolute crossing by continuity. B specifies the eventual ordering only. No crossing count, full spectral gap or single pair matching every finite list is asserted.

**18–31.** On an active bond, summing each label gives $2W$ versus $2$ when inactive. Thus positive/negative product odds are $W^2$ on even bonds and $W^{-1}$ on odd ones. The associated bond means are $p=(W^2-1)/(W^2+1)$ and $-q$, respectively. Start with independent signs $\tau_i$ of those means. Each word with $`\prod_i\tau_i=1`$ lifts to exactly two spin configurations. For a bond observable $f$, its ring expectation is $`\mathbb E[f(\tau)(1+\prod_i\tau_i)]/(1+(-v)^{N/2})`$. An arc with unconditioned mean product $a$ and complement $a'$ thus has conditioned mean $(a+a')/(1+aa')$. The complement correction vanishes on fixed blocks since the absolute means are below one. At the bath the spin law is uniform and the active and inactive high-label probabilities are $3/4$ and $1/2$.

The active high-label probability at $b$ is $3^b/(1+3^b)$. Hence $m=(3^b/(1+3^b))\log 3-\log 2$, $`m_*>0`$ since $`27>16`$, and $m'$ is the variance of two distinct log weights. On $b\ge1$, $`W'=mW>0`$. The values $W(2)=5/4$ and $W(3)=7/4$ give $`1/9<x<y<3/11`$ in the $q$ coordinate. This verifies existence, uniqueness and the temperature order.

**33–39.** Write $T$ for the simultaneous signed swap and $Q_s$ for the joint conditional law of the two outer groups in each layer. $T^2=1$ and the central products are unchanged, even in the minus layer. With all other labels fixed, the two directed equilibrium fluxes have the same factors from uniform spins and retained labels and the common factor $`Q_s(a)Q_{Ts}(a')`$. Redrawing both outer groups also when a swap leaves the spins fixed matters. Summing both incident groups first makes a resampled spin fair at the bath. Thus spin resets and label refreshes are conditional Gibbs updates. Positive resets reach every spin word and positive label refreshes then reach every decoration. All kernels stay the same as their strictly positive intensities vary.

For a one-layer observable $f$, the common clock contributes $`(P_+\otimes P_- - I)(f\otimes 1)=(P_+f-f)\otimes1`$ and likewise for the other layer. Treating the two layers as independent processes would fail for general joint observables. Linearity suffices for this energy. A backwards dependency path has bounded range and boundedly many next events. A fixed length- $k$ ordered sequence contributes at most $(ct)^k/k!$ by ordered Poisson integration. Counting paths and absorbing range in the constant gives the stated tail. At each fixed time, local convergence followed by a finite period average is therefore valid. Fixed-order derivatives also use only finitely many generator applications to local functions, or can be taken directly in the limiting formula.

### Lines 41–67 · Full energy and the observable edge

**43–58.** Set $r=1+u_\chi$. For an arc of length $2j$ the product of means is $(-v)^j$. An extra bond multiplies it by $p$ or $-q$, averaging to $A_0(-v)^j$ for length $2j+1$. At separation one the central exchange leaves the product alone. Each external endpoint exchange adds a signed distance-two product and removes the old one. The two sums of distance-two sources agree after parity averaging. Both resets kill the old correlation in expectation. Therefore

```math
 D' = -(2+2r)D,\qquad
 C_1'=2\chi C_2-(2+2r)C_1,\qquad
 C_d'=2\chi(C_{d-1}+C_{d+1})-(4+2r)C_d \quad(d>1).
```

The stated conjugation gives a reflecting walk with rates 2 to each available neighbour. The missing left jump at $d=1$ explains the boundary coefficient. Its contraction on bounded data gives $|I_\chi|\le1$. The initial data are summable, the generator is bounded and the half-integer cosine basis has squared norm $\pi/2$ on $[0,\pi]$. Substitution verifies eigenvalue $-2z$ including the first row.

Multiplying the geometric series in line 58 by the conjugate denominator gives $1+2v\cos(2\theta)+v^2=(1+v)^2-vz(4-z)\ge(1-v)^2$. Using $\cos(3\theta/2)=(1-z)\cos(\theta/2)$ leaves $\cos(\theta/2)$ times the numerator of $F_\chi$. Inversion contributes another $\cos(\theta/2)$, giving $1-z/4$ and the displayed normalization.

**48–52, 60.** The parity-specific adjacent correlations are $`C_1+D,C_1-D`$. The mean number of active labels per bond is

```math
 \frac12\left[2\frac{1+C_1+D}{2}+\frac{1-C_1+D}{2}\right]
 =\frac{3+C_1+3D}{4}.
```

After any refresh the excess over the conditional bath mean vanishes. Future spins ignore labels, and any event that can change the activity also refreshes that group. The competing rates for loss of initial memory are $2r$ from resets, 2 from exterior clocks and $\lambda$ from its own clock. The central clock has zero contribution. The weighted initial activity times survival contributes

```math
 \frac{R}{4}e^{-(2r+2)t}\big[2(1+p)B_{\chi,e}+(1+q)B_{\chi,o}\big].
```

Adding $`m_*(C_1+3D)/4`$ and summing layers proves (1) with the stated sign. At zero $A_0+3(p+q)/2=2p+q$. Positivity and strict increase of $p,q,R$ give the strict initial ordering in line 7.

**62–67.** For $\lambda=2r+2z$, the continuum contribution to $G$ in this layer has signed density

```math
 \frac{m_*}{4\pi}\frac{(1-z/4)F_\chi(q,z)}{\sqrt{z(4-z)}}\quad(0<z<4)
```

with respect to $d\lambda$. The remaining atoms have rates $2r+2$ and $2r+2+\lambda_{\chi,h,j}$. For fixed $`\delta>0`$ the second band begins $2\delta$ higher. The lower edge is continuous even when its first coefficient vanishes.

Changing variables to $z$ gives $`I_\chi=\pi^{-1}\int_0^4 e^{-2tz} z^{-1/2}\sqrt{1-z/4}\,F_\chi(q,z)\,dz`$. Taylor expansion at zero with bounded local second derivative and exponentially small far part yields

```math
 I_\chi=\frac{1}{\sqrt{2\pi t}}
 \left[K_\chi+\frac{F'_\chi(q,0)/4-K_\chi/32}{t}+O(t^{-2})\right].
```

Here the prime means $z$ derivative. The complete second coefficient confirms the $1/4$ in the cancelling case. Direct substitution gives

```math
 K_+(x)=31/1072,\quad K_+(y)=0,\quad
 K_-(x)=95/1072,\quad K_-(y)=(3-\sqrt5)/4.
```

The zero is exact from $y^2+4y=1$. There $`F'_+(y,0)=v(1-A_0)/(1+v)^2>0`$. Thus A has ratio asymptotic to $`F'_+(y,0)/(4K_+(x)t)`$, while B tends to $2.155092442\ldots$. All four eventual signs are positive. Taking $\delta=0$ first would retain both leading weights. Taking late time first on a fixed finite ring would instead involve discrete modes. Neither exchange of limits is used.

### Lines 69–87 · Exact matching and adaptive queries

**69–73.** Merge repeated times, take the maximum order there and fill in missing lower orders for both starts. The common initial value costs no condition. With $d$ the order at zero one needs $d$ rows there and $d_i+1$ at each positive $t_i$. An extra positive time handles the empty list. Multiplication by $4e^{2t}$ acts on these completed lists by triangular maps with nonzero diagonal, including the known initial value. Each parity can use $M$ equally frequent slots by repeating a spatial pattern of length $2M$.

**73–77.** At zero shifts the sensitivity in a plus-layer slot is the indicated column of $L$ times $-t e^{-(2+\lambda_j)t}/M$. Time derivatives commute with rate derivatives. Write $f(q)=(1+q)/(1+q^2)$. Then

```math
 \det L=2R_xR_y(1+x)(1+y)[f(x)-f(y)]<0
```

because $`f'=(1-2q-q^2)/(1+q^2)^2>0`$ throughout this interval. A one-parity adjustment would lack the two independent temperature directions.

For a zero linear combination of the sampled columns, the underlying function already vanishes at 0 by its factor $t$. The zero through derivative order $d$ gives multiplicity at least $d+1$ there before division and $d$ afterwards. Positive multiplicities are unchanged. Removing the common factor leaves $M$ exponential terms with at least $M$ zeros counted with multiplicities. Divide by one exponential, differentiate, and use Rolle's theorem with multiplicities to reduce both counts by one. The base case is a nonzero constant. An identically zero derivative leaves only the constant, which must also vanish. This proves independence for general distinct real exponents, including the adaptive ones. The equally spaced case also reduces to a polynomial of degree at most $M-1$ under the stated injective substitution with nonzero derivative. The full $2M$-square matrix is a row/column permutation of the tensor product of the two invertible matrices.

**79.** The compact rate bands in (1) give smooth finite derivative data in all parameters. Extend shifts to a neighbourhood of zero to apply the ordinary implicit function theorem, then restrict to small positive $\delta$ common to both branches. All adjustable rates start strictly inside the allowed interval. They vary continuously to the same reference, so the supremum over the common periodic assignment tends to zero for the rate differences. For the curves, $|e^{-at}-e^{-bt}|\le t|a-b|$ for $a,b,t\ge0$ and the slot weights sum to one. After restoring $e^{-2t}$, bounded $H_\chi$ and $\sup t e^{-2t}=1/(2e)$ give uniform convergence. Existence is local for each list. No list-independent splitting or numerical conditioning is required.

**81–85.** Fix the reference before observing a single query. Multiples of $2^{j-1}$ excluding multiples of $2^j$ have density $2^{-j}$ on each parity. One exceptional origin has zero density. The spin dynamics never sees these slots. For each fixed order $k$, differentiating a slot exponential costs at most $2^k$ for $t\ge0$, so spatial and derivative limits follow by tail truncation. Through level $J$ the counts in a parity period are $2^{J-j}$ for $j\le J$, leaving exactly one tail slot. Replacing the tail at $3/2$ changes each order- $k$ baseline derivative by at most $2^{k+1-J}$.

The dimension of the implicit system is fixed by the completed transcript, independently of $J$. For clarity, at each needed time and in each channel use the derivative list of

```math
 B_{\rm ref}+E_J+\mathbf 1_{\chi=+}
 \sum_{j=1}^M 2^{-j}
   \left(e^{-\lambda'_{h,j}t}-e^{-(1+2^{-j})t}\right),
 \qquad E_J=B_{\rm truncated}-B_{\rm ref}.
```

The list of $E_J$ values and derivatives is a finite vector tending to zero. Multiply by the **exact** shift factors using the product rule. At zero error and zero shifts the derivative in the $2M$ unknowns is the previous invertible matrix with changed nonzero column weights. Thus the same neighbourhood handles all sufficiently large $J$ and small shifts. The tail slot can share a baseline rate with slot 1 because it has a separate location and is held fixed during adjustment. The two solutions may use the same $J$ and arbitrarily close rates. Truncation by itself would leave an error.

**87.** A deterministic rule follows the same path on any two instances realizing a prefix. If it asks for query $B+1$ along the reference, a periodic realization of the first $B$ answers contradicts its uniform budget $B$. It therefore stops, and there are realizations with incompatible correct outcomes for its terminal prefix. This includes budget zero. If termination is assumed on the reference, the terminal prefix suffices directly. No conclusion follows here for randomized rules or instance-dependent finite stopping only on periodic inputs. An exact open interval determines the analytic curves by continuation, since (1) has bounded spectral support.

### Lines 89–96 · Explicit certificate

**89–95.** In $4e^{2k}G$ the shift removes $(1-e^{-2\delta k})H_s$ at baseline rates. The two plus-layer mean changes add $e^{-2k-2u_+k}L\Delta B$. Solving gives the printed vector, with $s=-$ for A and $s=+$ for B. The compensating factor involving $u_+$ matters even though the error from dropping it in B is second order in $\delta$.

**96.** Independent rational bounds give the following strict intervals. Each entry of $L$ lies between 0 and 1.

| Quantity | Lower bound | Upper bound |
|---|---:|---:|
| $b_x$ | 2.0937289496 | 2.0937289497 |
| $b_y$ | 2.7830366719 | 2.7830366720 |
| $\det L$ | −0.006905844 | −0.006905843 |
| $`K_-(y)/K_-(x)`$ | 2.155092442 | 2.155092443 |

The adjugate row sums are below 2, so the inverse infinity norm is below $`2/0.006<400`$. Direct column-sum bounds give the stronger $`<158`$. Using $`m_*<1/7`$, $`R<1/4`$, $`p,q<1`$ and $|I|,B\le1$ gives $`|H_s|\le4/7+6/4<10`$. For $1\le k\le3$, $`e^{2k}<3^6`$, $`e^{2u_+k}<3`$ and $1-e^{-2\delta k}\le6\delta$. At $\delta=10^{-18}$ the resulting per-mean bound is

```math
 \epsilon=400\cdot3\cdot3^6\cdot6\delta\cdot10
 =6561/125000000000000=5.2488\cdot10^{-11}<10^{-9}.
```

An independent sign check uses the factored baseline polynomial $P_0$ with nodes $1/6,1/4,1/3$. Let $s,t$ be their first two power sums, $\rho=3\epsilon$ and $Z=1/3+10^{-3}$. Expanding the changes of the elementary symmetric functions in line 96 gives

```math
 |\Delta P(z)|\le \rho Z^2+
 Z\rho(2s+\rho+1)/2+
 \rho[3s^2+3s\rho+\rho^2+3(s+t+\rho)+2]/6
 < 2.551\cdot10^{-10}
```

for $|z|\le Z$. At the six endpoints $`|P_0|\ge10^{-3}((1/12)^2-10^{-6})>6.943\cdot10^{-6}`$, with opposite signs in each pair. The intervals are disjoint since $`2\cdot10^{-3}<1/12`$, and lie strictly between $e^{-2}$ and $e^{-1}$. Thus each cubic has three distinct real roots in the required brackets. Newton's identities recover all three prescribed power sums, and $-\log$ maps the roots to legal rates. This proves simultaneous exact feasibility for each parity and each branch. The small splitting concerns existence, with no claim of accessible experimental times.

## Replay and independent checks

The target directory contained `TARGET.md` alone. I read the eight linked files from [the specified commit][pin] into one disposable directory, verified the manifest, inspected the code, and ran the [README procedure][readme]. The submitted files were left unchanged. [The output](verification_output.txt) contains the original stdout, comparison status, independent results and failure messages. The automatic Lean verdict and the Python replay answer different questions.

### Audit of [check.py][checker]

| Lines | Check and result |
|---|---|
| 1–25 | Six spins and nine binary labels give $2^{15}=32768$ states **per marginal**. XOR parity tests activity. High active count $h$ and active count $n$ give energy $n\log2-h\log3$. |
| 27–52 | Masking exactly the redrawn variables retains the central group on swaps. Flipping both bits for unequal spins on plus or equal spins on minus implements the signed permutation. Destination weights use post-update activity. The denominator 256 covers up to four active redraws or three and a fair reset. Integer divisions are exact. Key and mass assertions check normalization. |
| 54–69 | The forward operator collects mass by retained coordinates and redistributes at destination, subtracting the full exit-clock term including self updates. Scale $25600=100\cdot256$ converts integer rates. $3^{bh}2^{b(9-n)}$ differs from the Gibbs weight only by a common factor. |
| 70–100 | For $b=2,3$, neither $p$ nor $q$ vanishes. Both conditioned means and the complementary arc formula agree with the direct Gibbs sum. At equilibrium active and high active counts per bond are $3/4$ and $9/16$. This explains the terms $3$ and $9/4$ at order zero. The two tested log coefficients have the correct signs. The factor $1/3$ averages the three slots per parity. The recurrence has reflecting boundaries at distances 1 and 5. |
| 101–110 | The invariant vector at $b=1$ and the order 0–4 comparisons for both signs at $b=2,3$ all pass. These are auxiliary preparations, with unit resets. They do not by themselves validate the simultaneous joint kernel or the two chosen nonintegral inverse temperatures. |
| 111–148 | Rational endpoints are rounded down/up on a $10^{-32}$ grid. All four product endpoints are included. Reciprocals are taken only off zero, with reversed endpoints. The printed integers enclose the interval. |
| 149–180 | The log series runs to odd degree 127. The missing positive terms are bounded by $2z^{129}/(129(1-z^2))$. The exponential polynomial is degree 68 with absolute remainder at most $4^{69}/(69!(1-4/70))$ on the tested domain. Both temperature brackets are checked by endpoint inequalities. The integer square root encloses $y$. |
| 182–210 | Inverse norm, determinant, ratio, perturbation size and endpoint signs are valid. Containing zero in the interval for $y^2+4y-1$ alone would be insufficient for equality. The defining quadratic gives equality analytically. Distinct brackets follow immediately from spacing. |

The [scope notes][notes] lines 14–20 accurately distinguish the finite tests, adaptive scope and limitations. The [development log][log] and [trace][trace] describe a selected history. The five embedded file snapshots and both archived runs match the pinned files. This checks consistency only. It does not certify the completeness or chronology of the author's research history.

### Reproduction without the submission

Run `python3 -B verify_review.py` using only Python 3.9+ standard libraries. Adding `--pinned-dir DIR` checks an existing copy against the fixed manifest digest, snapshots and archived outputs. It never executes third-party code. The pin is optional. The independent tests include the following.

- Joint local balance uses explicit conditional probabilities compared against Gibbs factors from counting active high labels. It covers all $2\cdot16^2$ local spin and parity cases, both signs together and all outer label assignments. Central and remote factors cancel. The six-site spin test applies a backward operator pointwise at reset rates $8/7,6/5$ and separately sums the Gibbs weights for 60 arcs.
- The edge test sums the half-integer cosine recurrence at rational cosines. A second calculation folds a rate-4 walk about $-1/2$. Its two images at displacements $j,j+1$ have leading mass one in units $1/\sqrt{2\pi t}$ and next coefficient $1/32-(j^2+(j+1)^2)/16$, from expanding $e^{-4t(1-\cos\theta)}\cos(j\theta)$ at zero for each image. Geometric moments recover the subleading coefficient independently.
- The temperature check bounds $\log2$ and $\log(3/2)$ via $-\log(1-1/m)$ for $m=2,3$, using 160 terms and a geometric tail. Positive exponentials use 76 terms beyond the constant with bounded remainder and outward rational endpoints. The cubic test uses the uniform polynomial perturbation bound above. Two sample confluent matrices are reduced exactly and three finite dyadic truncations checked. These finite tests supplement the arbitrary-list proof.
- For a **numerical** reconstruction the walk is uniformized at rate 4 through 180 events. The largest Poisson mean is 12 and the omitted mass bound is below $10^{-110}$. The calculation uses 78-digit decimal arithmetic and bisection. Solving for the two parity corrections using unscaled energy and evaluating the resulting roots gave maximum label-rate change about $1.42\cdot10^{-13}$ and maximum absolute residual below $9\cdot10^{-76}$ over twelve comparisons. These are diagnostics subject to rounding. The rational sign margins establish exact existence.

The normal run requires each mutation to fail at a specific check. `--mutate NAME` runs just that faulty case. The transcript records individual exit statuses. The controls cover changing the signed swap, drawing fair exterior labels, dropping a survival channel, omitting ring conditioning, doubling the cancelling coefficient, counting one even label, inflating the cubic uncertainty, duplicating a rate, adding the redundant value at zero, losing dyadic tail mass and omitting the plus-shift compensation.

## Sources opened and duplicate check

The public hash-route page is a JavaScript shell. I opened the [official published HTML at a fixed revision](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a1de687eaf5cfb7219223ef9b9760b0217333a08/commons/p/PC-001362/index.html) and the [problem index](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv). The full problem text matches trace line 8 verbatim. The issue body matches the supplied target after trimming outer whitespace. The official card lists #370 as an accepted earlier case. Its checker scope is narrower than the public question.

### Submitted comparisons

I opened all three earlier issues and the pinned proofs directly. Their UTF-8 proof and issue-body SHA-256 digests agree with trace lines 1–3 and 9–11, respectively. The audit concerns what the sources establish in comparison with #4505. The new proof is self-contained.

| Source | Material checked and overlap |
|---|---|
| [#370](https://github.com/OpenRSI-Foundation/physics-commons/issues/370) · [proof](https://github.com/DTitovAI/physics-commons-research/blob/90a0010d0c910c260746b3001bfe190247a4e850/pc-1362/proof.md) | Opening result and sections on density and total energy. A decorated chain with 16-state labels gives a positive edge $16/13$ and powers $3/2,5/2$. Earlier cancellation and a crossing are correctly credited. |
| [#4442](https://github.com/OpenRSI-Foundation/physics-commons/issues/4442) · [proof](https://github.com/DTitovAI/physics-commons-research/blob/3ba1723c7293c058e5a0ff40d4eb4de58eb1bb75/pc-1362-zero-edge/proof.md) | Sections 2–5 contain binary alternating decorations, the reflecting separation walk, the initial redraw transient, the same special $q$ values and gapless pairwise crossings. |
| [#4478](https://github.com/OpenRSI-Foundation/physics-commons/issues/4478) · [proof](https://github.com/DTitovAI/physics-commons-research/blob/86d67d1bc7f0365854d84fda819e73e639d16969/pc-1362-crossing-diagram/proof.md) | Sections 1–3 and 6 give the reset shift $2r$, the plus-sector kernel and cancellation criterion, zero/one/two crossings, and convergence of finite-window profiles and fixed moments as a crossing escapes. This is the closest overlap. Convergence there leaves room for exact discrimination from a finite value. Here both preparations are fixed and the requested data coincide exactly. |
| [Klich, Raz, Hirschberg and Vucelja, PRX 9, 021060](https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevX.9.021060/fulltext) | The publisher full text, Sec. III, equations (12)–(14), defines strong cancellation and counts zeros of the slow-mode coefficient. The power improvement here retains the exponential rate. |
| [Bera, Walker and Vucelja](https://arxiv.org/html/2308.04557v1) | The rate pairs around (27) vary with a load factor while their ratio and the equilibrium law stay fixed. Kinetic dependence is prior work. |
| [Teza et al.](https://arxiv.org/html/2502.01758v3) | The review covers thermal speedups and the Markovian slow-mode formulation, especially §2.1.6, (33)–(35). The submitted characterization as a survey is accurate. |
| [Pomares et al.](https://arxiv.org/pdf/2603.11326) | Section 3.1, especially (41)–(43), describes a thermodynamic spectral integral in the square-lattice antiferromagnet. The authors identify the reasoning as heuristic. The ladder calculation derives its own density. |
| [Taye](https://arxiv.org/pdf/2610.41591) | Theorem 1 compares the whole slow sector for finite reversible relative-entropy relaxation. Equations (39)–(40) treat rate and stationary-reference perturbations. Those bounds concern finite-time crossing stability. |

The arXiv articles were checked in the authors' full-text HTML or PDF and the PRX paper through the APS article endpoint. I checked the comparisons in the submission, without assuming byte identity of alternative PDF renderings with historical downloads.

### Additional prior art

I searched the [Commons issue tracker for PC-1362](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-1362%22), “Mpemba” and “continuous edge” with “energy”, and searched web and arXiv literature for finite observations, identifiability, inverse relaxation, slow-mode switching, kinetic Ising quenches, continuous spectra and truncated exponential moments. I found the three same-card predecessors above and these relevant neighbouring results.

- [Lu and Raz](https://pmc.ncbi.nlm.nih.gov/articles/PMC5441807/) treat inverse heating and spectral criteria. [González-Adalid Pemartín et al.](https://arxiv.org/pdf/2308.04094) design relaxation shortcuts with equilibrium observables and one or two quenches. [Teza, Yaacoby and Raz](https://arxiv.org/pdf/2209.09307) study changes in the leading relaxation direction at an eigenvalue crossing. These anticipate individual mechanisms.
- [#2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2523) and [its proof, §§3–4](https://github.com/DTitovAI/physics-commons-research/blob/c34b2c32825fae6987b84937c4d6130524fd933e/pc-1359-phase-passage/proof.md) preserve phase-entry laws with variable late rankings in finite thermal dynamics. The observations and the spectral setting differ. The extra search hit [#4516](https://github.com/OpenRSI-Foundation/physics-commons/issues/4516) concerns coarse-grained entropy production and was filed after #4505.
- [Di Dio and Schmüdgen, §5, Theorem 19](https://arxiv.org/pdf/1809.00584) discuss Richter's finite atomic representation of truncated moments. Finite moment matching alone gives no equal-slot periodic implementation with a specified common Hamiltonian, a fixed transition support and two imposed opposite edge behaviours.

**Novelty assessment.** I found no earlier solution combining an arbitrarily close pair of reversible generators on the same moves, exact two-preparation interpolation for arbitrary finite derivative lists, and opposite orders at a common continuous energy edge. The fixed-reference argument further handles deterministic bounded adaptive observation. This is a bounded search, with no claim of priority or of a general solution to PC-1362.

[pin]: https://github.com/DTitovAI/physics-commons-research/tree/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data
[proof]: https://github.com/DTitovAI/physics-commons-research/blob/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data/proof.md
[readme]: https://github.com/DTitovAI/physics-commons-research/blob/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data/README.md
[checker]: https://github.com/DTitovAI/physics-commons-research/blob/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data/check.py
[notes]: https://github.com/DTitovAI/physics-commons-research/blob/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data/review.md
[log]: https://github.com/DTitovAI/physics-commons-research/blob/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data/log.md
[trace]: https://github.com/DTitovAI/physics-commons-research/blob/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data/trace.jsonl

VERDICT: Minor issues only
