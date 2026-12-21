# PC-2258 · Local energy splittings, basin weights and a test of independence

## Scope and results

I get two partial results. Energies are classical, $k_B=1$, and entropy is in nats.

* **An unpinned three-dimensional metallic glass, at one size.** In the published $N=1200$ double-well catalog the coldest preparation has 131 screened pairs in the $10^{-3}$ window across 81 of 1,024 glasses. After the all-ID exclusion in Section 2, loops force at least **16 states in one coordinate** at $W=T=0.1$, $\delta=0.02$, and in a different glass at $W=T=0.4$, $\delta=0.05$. A separate square gives a conditional forward relative-entropy lower bound above 0.2 nat for binary product fits. Section 3 weights disjoint squares by their mass in the recorded catalog.
* **A randomly pinned, core-regularized version of a polydisperse glass former, in growing volume.** I prove the presence of an absolutely continuous component extending to zero. With probability tending to one, at least $cVx$ distinct elementary neighbors have $`0<\Delta E\le x`$ whenever $`0<x\le4\,10^{-5}`$ and $Vx\to\infty$. Their barriers exceed 0.325 and exactly one mobile particle moves in each. For this subpopulation I obtain matching order, the scale of the smallest splitting, and the leading low-temperature Shannon entropy of the quenched basin labels under thermal resampling in the prepared sectors. A binary approximation using the actual splittings gets this leading term right even with unequal vibrational prefactors. A fixed positive gap misses it.

The second result is a rare-event bound. Its positive constant can be extraordinarily small. It provides no useful numerical estimate of the bulk entropy bend. Neither result settles the thermodynamic splitting law of the unpinned liquid.

### Assumptions for the unpinned catalog

* **Physical interpretation.** The physical splitting counts and loop bounds assume correct identification of distinct minima and their connecting saddles, and absolute error at most $\eta=10^{-5}$ in each **signed total energy difference**. The CSV replay checks reported values and path labels. It cannot certify these assumptions.
* **Probability model.** The numerical odds and relative-entropy bounds test energy-only target probabilities $`P_i\propto e^{-U_i/T}`$ on recorded minima against independent-coordinate fits in which each tested transition changes exactly one coordinate. The square bound conditions on four IDs. The catalog-wide calculation normalizes within each glass over all recorded IDs and assumes $10^{-5}$ error **per vertex relative to a common additive shift** in that glass.
* **Scope.** The catalog supplies no independent bound on minimization or saddle error and no control of basin free energies. Part I makes no unconditional physical splitting claim and gives no numerical bound for actual basin probabilities, missing minima or the bulk entropy. Part II derives its own basin estimates for a different, pinned ensemble.

### Relation to the question and its sources

[Gao et al., especially Sec. III](https://arxiv.org/abs/2211.13511v4) ([journal](https://doi.org/10.1103/PhysRevB.107.174206)) exhibit an entropy turn for a lattice model with discrete bond energies. Their mapping does not require every saddle crossing to change exactly one independent bond. My obstruction has that extra hypothesis. [Ciarella et al., Secs. II and IV](https://arxiv.org/abs/2212.05582v4) ([journal](https://doi.org/10.1038/s41467-023-39948-7)) use the classical energy difference as a feature and compute a quantum eigenvalue difference along a path. A quantum cutoff, a barrier cutoff and a cutoff on $`|U_2-U_1|`$ select different events. Their discussion of missed pairs also cautions against inferring a gap from trajectory zeros. I use their pair law in Part II with explicit changes. Equilibrium random pinning has a precedent in [Ozawa et al.](https://arxiv.org/abs/1412.4911), who study another interaction and pin selection rule.

The [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2258) suggests a multi-size polydisperse histogram. I have an analytic size bound for a modified ensemble and an empirical histogram for another system at one size. I do not claim to have run that proposed simulation. In both parts a pair is counted once for a given environment. There is a distinction between all the edges discovered in one explored metabasin (Part I) and edges incident to one prepared minimum (Part II). In particular, neither count can simply be summed as independent bits of entropy.

## I. A finite-volume measurement and a necessary test on thermal weights

### 1. Measurement rule

I used [Mocanu's Zenodo record 7117711](https://zenodo.org/records/7117711), second dataset, and the preparation and path criteria of [Mocanu et al., Sec. II and Table I](https://doi.org/10.1063/5.0128820) ([preprint](https://arxiv.org/abs/2209.09579)). This is the 4:1:1 ternary smoothed Lennard-Jones mixture KA2, in reduced AA units, $\rho=1.35,\ V=8000/9$. The authors equilibrate the liquid with swaps at $T_f$, explore at 0.4, periodically minimize by conjugate gradients and examine paths using a climbing image and 64 images. The results below concern the sampled paths. I did not recompute the saddles. Table I provides the denominators, including glasses with no surviving row.

Use the intersection of the two effective-mass files at each temperature keyed by glass and ordered minimum IDs. The mass suffixes 01200 and 05250 are not sizes or extra trials. Check equality of the two reported endpoint energies and asymmetry between files, consistent energy per vertex, unique keys, and $`|B_f-B_r-A|<10^{-10}`$ for asymmetry $A$. Set $`y=1200(e_2-e_1)`$ from the per-atom endpoint columns. Require **in both files**

```math
\begin{split}
& n_{\rm intermediates}=0,\quad \min(F_{12},F_{21})\ge1,\quad
\min(B_f,B_r)\ge0.01,\quad d_{\rm Euclidean}\ge0.1,\\
&1\le {\rm PR}\le20,\quad A,y>0,\quad |A-y|\le2\,10^{-6}.
\end{split}
```

Here $F$ is the observed transition count. For the strict screen require PR at most 10 and both counts at least 3. These operational cuts suppress barely separated endpoints and large participating groups. A finite PR at one size cannot prove localization as size grows. In the 05250 files respectively 1, 3, 3, 0 rows have $`|A-y|>10^{-4}`$. The forward-minus-reverse identity alone would miss these discrepancies. At 0.558 the two files have 20,692 and 20,579 rows with only 20,555 matched keys. No unmatched entry was used as a second observation.

Write $U_i$ for the true energy of minimum $i$. To interpret the screened counts physically, assume that the recorded IDs distinguish the correct minima, the recorded saddles connect those minima as indicated, and $`|(U_j-U_i)-y|\le\eta=10^{-5}`$ for each retained ordered pair. The internal consistency checks do not prove this accuracy or certify the paths. For a window $x$ retain $`\eta<y\le x-\eta`$, so the full error interval is inside $(0,x]$ under these assumptions. The resulting cumulative histogram is deliberately conservative at both ends. A cell gives distinct pairs / distinct glass IDs. Parentheses give the strict result.

| $T_f$ | glasses | screened before window | $10^{-4}$ | $10^{-3}$ | $10^{-2}$ |
|---|---:|---:|---:|---:|---:|
| 0.488 | 1024 | 28800 | 15 / 11 (8 / 6) | 131 / 81 (57 / 45) | 1407 / 295 (694 / 210) |
| 0.509 | 512 | 29731 | 16 / 12 (6 / 6) | 168 / 84 (74 / 58) | 1398 / 246 (597 / 178) |
| 0.558 | 256 | 13297 | 6 / 5 (2 / 2) | 64 / 43 (14 / 12) | 686 / 149 (154 / 74) |
| 0.617 | 128 | 6772 | 4 / 4 (2 / 2) | 39 / 21 (9 / 8) | 378 / 95 (57 / 31) |

For $a$ pairs and $n$ glasses the measured cumulative number per volume is $9a/(8000n)$. For example the first row gives $27/1638400,\ 1179/8192000,\ 12663/8192000$. The verifier gives all twelve fractions. Different exploration periods and repeated appearances of a defect in different backgrounds limit comparisons between rows.

One can bound incidence without assuming independent pairs. Under i.i.d. glass trials at each temperature and a fixed observation protocol, let $p$ be the chance of at least one screened detection in a glass. The following are simultaneous one-sided lower bounds for the primary 12 cells at nominal 95% coverage, conditional on the analysis choices being fixed independently of the data. The analysis is exploratory, so the table is also interpretable simply as an exact binomial sensitivity calculation with no adjustment for choosing the screens.

| $T_f$ | $10^{-4}$ | $10^{-3}$ | $10^{-2}$ |
|---|---:|---:|---:|
| 0.488 | .0041 | .0584 | .2513 |
| 0.509 | .0094 | .1233 | .4216 |
| 0.558 | .0040 | .1113 | .4977 |
| 0.617 | .0050 | .0882 | .6280 |

For $k$ hits invert $`\Pr_p[\mathrm{Bin}(n,p)\ge k]\le1/240`$ down to a grid of $10^{-4}$. The upper tail at the true parameter falls below $1/240$ with probability at most $1/240$, by summing from its first qualifying count. Monotonicity and the union bound prove the assertion. With no false positives, $p/V$ lower-bounds the expected true count per volume in the explored glass, even under arbitrary missed detections. Neither this calculation nor the small observed energies extrapolate the incidence to $V=\infty$.

### 2. What an independent-level description must obey

Fix a probe $T$ and assume the same correct minimum and saddle identifications and signed edge-error bound as in Section 1. Give the recorded minima distinct tuples of discrete states. Allow arbitrarily many coordinates, arbitrary positive weights per state and per glass, and arbitrary missing vertices and edges. Require that each tested edge changes exactly one coordinate and that the log weight is a sum of single-coordinate terms up to normalization. The target ratios are those of the energy-only law $`P_i\propto\exp(-U_i/T)`$, with no assumption about which vertices were visited more often. Require error at most $\delta$ in log odds on every tested edge. Thus the fitted signed differences in energy units must agree with the observed ones to within

```math
b=T\delta+\eta.
```

This formulation includes freely fitted one-coordinate prefactors in the model. Unknown nonfactorizing basin volumes in the *target* would change the test. If their edge log ratios are bounded by $r$, replace $\delta$ by $\delta+r$.

**Loop lemma.** Orient a simple cycle and write its consecutive observed energy increments as $d_i$. A triangle must vary just one coordinate. A four- or five-cycle must also do so if

```math
\min_i |d_i+d_{i+2}|>2b
```

with cyclic indices. Indeed every changed coordinate must occur at least twice to return to the start. If two occur there is one occurring exactly twice. Its two changes undo one another and cannot be consecutive even across the join, since then a vertex would repeat. For lengths four and five they must be two steps apart in one cyclic orientation. Their fitted increments sum to zero. This proves the inequality test. In a four-cycle the largest permissible residual $2b$ is sharp for a single rectangle with unconstrained edge errors. Opposite increments can be replaced by half their difference and its negative on each of the two axes. The sums on opposite pairs have equal magnitude by telescoping.

Each forced cycle lies on a single coordinate line with all other states fixed. Two such lines sharing two distinct vertices coincide. Repeatedly union any two sets sharing at least two vertices. A resulting set of size $q$ requires at least $q$ states in one coordinate. Sharing one vertex would not suffice. The proof uses only observed edges, so filling in missing edges cannot cure a violation.

For extra protection against duplicate minimum labels, discard **both** endpoints of every within-glass pair of distinct recorded IDs whose energies differ by less than $10^{-4}$, using the union of IDs in the two files, whether or not adjacent. This exclusion affects graph edges, including those used to select squares in Section 3. All reported IDs remain in the catalog normalization, and the low-window counts use the original screens. Take all remaining screened edges with $y+\eta\le W$. Enumerate all simple cycles of lengths 3 through 5 and apply the lemma. Each entry below gives the number of glass samples forcing at least four states / maximum line size found. The last column gives the corresponding strict screen.

| $T_f$ | $W=T=.01,\ \delta=.05$ | $W=T=.1,\ \delta=.02$ | $W=T=.4,\ \delta=.05$ | strict at .4 |
|---|---:|---:|---:|---:|
| .488 | 1 / 4 | 50 / 16 | 98 / 14 | 62 / 14 |
| .509 | 0 / 0 | 40 / 10 | 99 / 16 | 47 / 8 |
| .558 | 0 / 0 | 17 / 12 | 40 / 9 | 10 / 5 |
| .617 | 0 / 0 | 6 / 4 | 17 / 6 | 1 / 4 |

Zero means the test found no forced line. At .4 the verifier also greedily packs 316, 289, 82 and 19 edge-disjoint forced cycles in the four rows. Each requires a distinct exception to the edge conditions in any binary fit.

**Witness at $W=T=.1$, $\delta=.02$.** At $T_f=.488$ the union of both files gives 36,837 distinct (glass, ID) keys. Removing 10,350 close IDs leaves 18,710 primary edges before applying $W$. The single 16-state line occurs in glass 1005. Among its 16 IDs the smallest distance from a witness energy to **any other recorded ID in that glass** is $0.00037464$, above the exclusion threshold. The raw search yields the following sufficient cycles.

~~~text
8 11 13         8 12 13
17 19 22        17 20 22        19 22 24        19 23 24
8 10 15 12      10 14 16 15     10 15 23 18     14 16 24 21
~~~

The largest absolute edge difference is $0.09584256$, so adding $\eta$ still leaves it below 0.1. The smallest opposite-edge residual on the four quadrilaterals is $`0.00966804>2(.1\cdot.02+\eta)=0.00402`$. Merge the first two triangles and then the four quadrilaterals in order. The four triangles in the middle row merge into a second set. The sets share IDs 23 and 24, forcing their union onto one line. The verifier prints the relative energies, checks each cycle against the CSVs and repeats these mergers.

**Witness at $W=T=.4$, $\delta=.05$.** At $T_f=.509$, glass 477, the following ten cycles suffice. The verifier supplies the 16 relative energies as integers in units $10^{-8}$ and checks each inequality and merger.

~~~text
23 35 44 42     23 36 45 40     23 40 83 42     35 43 69 48     35 44 85 48
40 48 85 83     42 46 86 83     44 63 93 85     46 63 93 86     48 69 93 85
~~~

**A quantitative entropy cost.** In glass 119 at $T_f=.488$ the strict square $11,16,13,19$ has relative energies $0,.17453748,.03815172,.17562492$. At probe $T=.1$ its rectangle residual in energy is .31201068 for the reported values. Any binary fit must use two axes on this square. Consequently its worst edge log-odds error is at least

```math
\frac{|0+.03815172-.17453748-.17562492|-2\eta}{2T}>1.55 .
```

There is also an entropy discrepancy independent of the fitting algorithm. Write $a,b,c,d$ for the target probabilities **conditional on these four states**, in cyclic order. The product of their two binary marginals has entropy exceeding the joint entropy by their mutual information. It is the closest product law in forward relative entropy, since the divergence to any product is that mutual information plus two nonnegative marginal divergences. The total variation from the product of marginals is $2|ac-bd|$ by multiplication. Relative entropy is at least twice the squared variation. Indeed grouping the positive and negative probability differences decreases relative entropy by convexity of $x\log x$, and binary relative entropy as a function of its first parameter has second derivative at least four and vanishes with zero slope at equality. Hence the excess is at least $`8(ac-bd)^2>0.2`$ nat. The verifier encloses exponentials by Taylor bounds, allowing $2\eta$ error relative to the first vertex. A product over the full tuple space remains a product on conditioning on this full rectangle. This conditional result gives no bulk lower bound without its thermal mass. It does not rule out interacting levels, collective moves changing several variables, or a good approximation to a single scalar entropy despite wrong individual odds.

### 3. How much probability do the loops carry?

**Conditional extension for fixed prefactors.** Suppose the target unnormalized basin weights at probes $`T_1,T_2`$ are $`a_i\exp(-U_i/T_j)`$ with arbitrary positive $a_i$ fixed between probes. If both fits use the same assignment of tuples, the difference of their additive log weights divided by $`|1/T_1-1/T_2|`$, with sign chosen consistently, is another additive energy fit. All $a_i$ cancel. Replace $T\delta$ in the loop lemma by $`(\delta_1+\delta_2)/|1/T_1-1/T_2|`$. In particular the 16-state bound at $W=.4$ still holds for errors .075 at both .1 and .4 since $.15/7.5=.02$. The strict square forces at least one error above .58 for binary fits, since $`(.31201068-2\eta)7.5/4>.58`$. This algebraic extension requires temperature-independent prefactors and a common tuple assignment. It supplies no control of anharmonic variation in the recorded glasses. The numerical relative-entropy bounds below use only energies.

**A catalog-wide lower bound.** Normalize the energy-only law separately over the union of all endpoint IDs recorded for each glass in either mass file, including vertices excluded from the graph tests. This is a precisely specified finite support, with no assumption of uniform coverage. Write $`\widehat U_i=1200e_i`$. For the weights assume a single constant $c_g$ for each glass such that

```math
  |U_i-(\widehat U_i+c_g)|\le 10^{-5}=\eta
  \quad\text{for every recorded vertex in glass }g.
```

This assumption also covers isolated and unmatched vertices. The signed edge bound alone cannot align disconnected components. Conversely, vertex errors alone allow $2\eta$ error on a difference. We retain the separate signed edge assumption for physical window membership. Use the primary graph after all-ID exclusions with $W=.4$ for both probes. Select vertex-disjoint squares. Even if one allows an arbitrary probability law $Q$ subject only to conditional independence of the two axes on each selected square, the forward divergence obeys

```math
 D_{\rm KL}(P\|Q)\ \ge
 \sum_R \frac{8(w_0w_2-w_1w_3)^2}{Z\,(\sum_{i\in R} w_i)^3}.
```

Here $w_i$ are true unnormalized weights, $Z$ their sum over the catalog for that glass and the four indices are cyclic within $R$. Partition into the squares and remaining singleton states. Expanding the log ratio gives the divergence of the partition masses plus the mass-weighted conditional divergences. The former is nonnegative, and the latter on each square is bounded as in Section 2. This proves the formula. The actual minimum in this relaxed fit class is the sum of mass-weighted mutual informations, attained by matching partition masses and fitting products of conditional marginals. It equals the increase in Shannon entropy for that optimum. This class is nonempty and requires less than a single globally consistent embedding. If each coordinate has at most three states then every simple four-cycle of one-coordinate moves has to be a rectangle, so any such independent fit must obey the bound.

To compute bounds under the vertex assumption, first remove $c_g$, which cancels in normalized probabilities. Subtract the smallest reported energy in that glass minus $\eta$ as reference. If $y$ is the reported energy above the reported minimum, enclose each weight between $\exp(-(y+2\eta)/T)$ and $\exp(-y/T)$. For exponent magnitude $x\ge0$, use

```math
 (1-x/n)_+^n\le e^{-x}\le (1+x/n)^{-n},\qquad n=2^{48},
```

by $1+z\le e^z$, with 48 outward-rounded squarings on a $10^{-36}$ grid. Bound the absolute numerator difference by the distance between the two product intervals, and both denominator factors from above. Round each contribution down to $10^{-12}$ nat. Sort positive contributions in decreasing order, breaking ties by the tuple of IDs starting with the smallest and taking the smaller neighbor first. Greedily accept cycles sharing no vertex with a previously accepted cycle. Sum per glass and average over all preparations, assigning zero bound to unrepresented glasses. Each cell gives the number of accepted squares / number of glasses contributing / lower bound in nats per prepared glass.

| $T_f$ | $T=.1$ | $T=.4$ |
|---|---:|---:|
| .488 | 515 / 177 / .00016545 | 749 / 218 / .00003606 |
| .509 | 558 / 153 / .00029452 | 769 / 185 / .00005684 |
| .558 | 186 / 83 / .00015409 | 226 / 90 / .00003178 |
| .617 | 47 / 32 / .00032328 | 56 / 37 / .00002901 |

These guaranteed costs are small after averaging. They are lower bounds, so they cannot establish accuracy either. In a larger support the divergence bound for each glass must be multiplied by the unknown target probability of the recorded catalog, by the same partition identity. This is why the existence of strongly incompatible local weights alone does not answer the bulk entropy question.

## II. A size-uniform no-gap theorem for a pinned off-lattice model

### 4. Ensemble and theorem

Use the nonadditive spheres of [Ciarella et al., Eq. (2)](https://doi.org/10.1038/s41467-023-39948-7) at number density one. For integer side $L$, take $N=V=L^3$ on a periodic cube. Diameters $\sigma_i\in[.73,1.62]$ can be held fixed, in particular sampled from the density proportional to $\sigma^{-3}$. Write

```math
\sigma_{ij}=(\sigma_i+\sigma_j)(1-.2|\sigma_i-\sigma_j|)/2,\quad
C=(5/4)^2,\quad
f(u)=u^{-6}-28 C^{-6}+48 C^{-7}u-21 C^{-8}u^2
```

for $`0<u<C`$, zero for $u\ge C$. The pair energy is $f((r/\sigma_{ij})^2)+g(r)$. Here are the changes and their purposes.

1. Put $h=1/40$, forbid $r\le h$, and let $g(r)=((2h-r)_+/(r-h))^4$ for $`r>h`$. This changes the law only at distances below .05. It makes a sufficiently dense sheet of pins impenetrable. We use this property essentially.
2. For strict stationary points add a vanishingly small generic field. With $`p(x)=\{x\}^2(1-\{x\})^2`$, add for every scalar particle coordinate $x$ the potential

```math
10^{-14}V^{-2}\big(a_x p(x)+b_x p(x+1/4)\big)
```

with independent uniform coefficients in $[-1,1]$, drawn once. The entire energy change is $O(V^{-1})$. The field removes possible spectator flat directions. In units of any central diameter below, the single-particle field, its gradient and Hessian entries are bounded by $10^{-11}$ directly by differentiation.
3. Sample the canonical parent at $T_f=.062$ and then mark each label pinned independently with probability $1/10$, fixing its position for the quench and subsequent thermal probes. Minimize the mobile coordinates by ordinary negative gradient flow. The parent law is the full finite-box Gibbs prescription at a supercooled preparation temperature. I make no assertion of a metastable phase theorem. Below I specify how much conditioning on a liquid event the probability conclusion tolerates.

For the size sequence $`L=2mB_0,\ B_0=10^6,\ m\ge1`$, let $M_V(I)$ count the distinct neighbors identified by the construction below, whose splittings are in a Borel set $I\subset(0,x_0]$, $`x_0=4\,10^{-5}`$. Constants in the following bounds are positive, finite and independent of volume, diameters and $I$. They need not be useful at simulation sizes. I prove

```math
\begin{split}
 c|I| &\le V^{-1}\mathbb E M_V(I)\le C_1 |I|,\\
 \Pr\{M_V(I)<cV|I|\}&\le e^{-c_1V}+8e^{-c_2 V|I|}.
\end{split} \tag{1}
```

The upper bound is only for the selected class. Its signed difference intensity has a uniform Lipschitz bound at zero. The lower bound applies to the full count of incident localized saddle neighbors. In particular no positive gap or integrated $o(x)$ pseudogap is possible for the full count in this ensemble. If the selected minimum splitting is set to infinity for an empty sample, the probability that it is $\le a/V$ is at most $C_1 a$, while the probability it exceeds $b/V$ is at most $`e^{-c_1 V}+8 e^{-c_2 b}`$ for fixed $a,b$ and sufficiently large $V$. This scale result needs no Poisson hypothesis.

**Regularity of the quench.** The pair term is $C^2$ off the hard core, including at cutoff by the three vanishing conditions on $f$. It is nonnegative and decreasing in distance, since $f''(u)=42(u^{-8}-C^{-8})\ge0$ in range and $f'(C)=0$. All finite-energy sublevels are compact away from contacts. For fixed admissible pins, stationarity in the mobile variables consists of as many equations as scalar variables. At every coordinate one of $p'(x),p'(x+1/4)$ is nonzero. Locally solve the equations for one field coefficient per variable. With the remaining coefficients fixed this is a $C^1$ map of positions to the solved coefficients. Its derivative is the negative Hessian multiplied on the left by an invertible diagonal matrix, by implicit differentiation. The image of its singular set is null. To see this on compact subcharts, cover by cubes of side $r$. At a singular point the linearized image lies in a hyperplane with diameter $O(r)$, and the error is $o(r)$ uniformly. Summing the resulting $o(r^d)$ volumes over $O(r^{-d})$ cubes in dimension $d$ proves the claim. Countable charts and integration over the remaining parameters and pins suffice, since the Gibbs law has a density. Thus all stationary points are nondegenerate almost surely.

Gradient flow converges because every limit point is stationary (energy decreases by the time integral of squared speed, and acceleration is bounded on the sublevel), the limit set is connected by nested closures of trajectory tails, and stationary points are isolated and finite there. Convergence to a nonminimum has zero basin volume. In a small ball at such a point split into expanding and contracting eigenspaces of the linearized flow. For two trajectories staying in the ball, a difference with expanding norm at least the contracting norm stays in this cone and grows exponentially in its expanding component. Indeed the nonlinear difference has norm bounded by an arbitrarily small multiple of the total difference, so the expanding norm has positive derivative bounded below by half the smallest expansion rate times that norm, and the contracting norm decreases at the nonzero cone boundary. Thus the points staying there project injectively to the contracting space with a Lipschitz inverse, a null graph. Pulling back by finite integer flow times preserves nullity by local invertibility. Countably many such neighborhoods suffice. This also applies when there are no contracting directions. Consequently a sampled quench ends at a strict minimum almost surely.

### 5. A robust single-particle double well

The construction is local. Fix a block center and measure coordinates relative to it in units $s$, the diameter of the central mobile label. Six pinned neighbors, with diameters within $10^{-10}$ of $s$, have nominal normalized centers

```math
(\pm1,0,0),\quad(0,\pm1,0),\quad (0,0,-5/4),\quad (0,0,5/4+t).
```

Allow coordinate errors up to $10^{-10}$ except that the last axial coordinate is specified exactly by $t\in[-10^{-5},10^{-5}]$. All effective diameters relative to $s$ differ from one by at most $`2\,10^{-10}`$. Write $q=(x,y,z)$. First consider just these six terms and the tiny field on

```math
P=[-.001,.001]^2\times[-.25,.25].
```

Extra pins below are out of range on $P$. In normalized units the force flow differs from the gradient flow only by a constant time change.

Here are the rational certificate details. For displacement $w$ from a pin with effective diameter ratio $a$, its gradient and Hessian are

```math
2a^{-2} f'(u)w,\qquad
2a^{-2} f'(u)\mathbf1+4a^{-4} f''(u)ww^\top,\qquad u=|w|^2/a^2.
```

The identity matrix is denoted by $\mathbf1$. Bound $f'$ at the two endpoints in increasing order, and $f''$ in decreasing order, using zero beyond cutoff. Use interval addition and multiplication with outward rounding to $10^{-16}$. The function `axial_test` checks the following sufficient inequalities, covering $P$ by slabs of thickness .001 in $z$ with the entire transverse square in each slab. Denote the potential by $U$, with constants from other particles omitted.

* $`H_{ii}-|H_{ij}|>60`$ on the transverse two-by-two block for both rows. On $|z|\le.01$, $`H_{zz}<-20`$.
* $`\mathrm{sgn}(z) U_z<0`$ for $.01\le |z|\le.21$, and $`>0`$ for $.22\le |z|\le.25$.
* On $.21\le|z|\le.22$ the full Hessian lies between $50\mathbf1$ and $300\mathbf1$ by row bounds. There $`-7<\partial_t U<-5`$ for positive $z$, and $\partial_t U=0$ for negative $z$.
* On the larger squares $|x|,|y|\le.04,\ .18\le|z|\le.25$, the transverse row margin exceeds 1 using slabs of thickness .005.

On the axis the lateral gradient components have magnitude below .001. Indeed for nominal equal diameters and positions they cancel for **every** tilt. With tilt fixed, coordinate and diameter errors perturb each squared normalized distance by less than $10^{-8}$ (distances below 2). Here $`u>.9`$, $`|f'|<20,\ |f''|<100`$, so substitution in the gradient formula changes each lateral component per pin by less than $10^{-5}$. Integrating the row bounds from the axis gives strict inward flow on the lateral faces of $P$. For each $z$ there is a unique transverse minimizer inside, depending $C^1$ on $z$. The second derivative of the reduced potential is the Schur complement of the transverse Hessian block. It is strictly negative on the middle slab and strictly positive on the two well slabs. The signs of $U_z$ give exactly three stationary points in $P$, two minima $`q_-,q_+`$ and a single index-one saddle.

This certifies adjacency. In the plane through the saddle at its $z$ coordinate the potential is at least the saddle value. Start on either side along the reduced curve just below this value. The flow remains in $P$, cannot cross that plane, and converges to the corresponding minimum. Taking starting points tending to the saddle, translate each flow in time to its first crossing of a fixed intermediate energy between that minimum and the saddle. The crossing times diverge by continuous dependence. Compactness and bounded speed give a limiting complete trajectory on each side. Its backward limit must be the saddle and its forward limit the corresponding minimum, by energy monotonicity and the list of critical points. All other mobile particles can remain at their quenched minimum throughout, by the isolation below.

For $`D=U(q_+)-U(q_-)`$, stationarity gives $`-7<D'(t)<-5`$. At zero tilt reflection symmetry of the reference configuration and the preceding $10^{-8}$ distance error bound give $`|D(0)|<2.5\,10^{-6}`$ by comparison of the two slab minima. Thus the range covers $`[-x_0,x_0]`$, and the preimage of $|D|\in I$ has length between $2|I|/7$ and $2|I|/5$. Nonzero splittings occur on either side of the crossing. There is no appeal here to generic continuity implying support at zero.

### 6. Sealing the chamber and separating higher minima

Use two sheets of pins. They are conditions on spontaneous positions and marks in the parent sample, not walls added after seeing the configuration.

* The inner sheet covers the boundary of the normalized cube of half-side 1.51. Divide each side into $2m_s$ equal intervals with $m_s=\lfloor1.51s/.03\rfloor$. Put a pin at every distinct surface grid point, with the same diameter tolerance as for the six pins. Allow errors $10^{-10}$ in normalized coordinates. The physical spacing is between .03 and .03125. The outer sheet covers the cube of **physical** half-side 5, with 320 intervals per side, arbitrary allowed diameters and physical errors at most $10^{-10}$.
* All distinct pins clear the core, and the covering radius of each sheet is at most $`.03125/\sqrt2+10^{-8}<h`$. A center cannot cross either nominal surface. The only mobile particle inside the outer sheet starts near a well. Exterior mobiles stay farther from every point in the inner cube than $`5-1.51(1.62)>2.025`$, the maximum cutoff. Thus even arbitrary exterior relaxation cannot affect the central energy differences. On $P$ the inner sheet has normalized clearance at least $1.26-10^{-10}$. It also clears the larger transverse well boxes above.
* In the inner cube where $`\|q\|_\infty\ge.45`$, choose the nearest face and at least five nodes along each tangential direction within .2 of the projection. This is possible even near a corner by taking five consecutive nodes toward the interior, since the normalized mesh is at most $.03125/.73$. Each of the 25 terms has $`u\le1.06^2+2(.2)^2+.00005<1.1^2`$. Their sum exceeds 2 by direct evaluation of $25f(1.1^2)$.

For the remaining cube $`\|q\|_\infty\le.45`$ the verifier certifies $`U>1.94`$ outside $|x|,|y|\le.04,\ .18\le|z|\le.25$, and $`U(0,0,\pm.216)<1.925`$. For clarity, reflect into the first octant for the nominal six pins. On each box take the maximum squared distance to each nominal pin, add .00005, sum $f$ there and subtract $10^{-11}$. This is a lower bound because the squared distance before perturbation is below 3.31, the tilt displaces a pin by at most .00001 and the other uncertainties by at most $10^{-9}$. Extra terms are nonnegative. Reverse the enclosure for the two test points, which have no extra terms. Split first along the specified well-box faces and then bisect a longest side until the bound succeeds. `global_test` uses exact rationals and needs 1,173 accepted boxes. The same lower bound on the middle saddle box exceeds 2.25. The two well energies are below 1.925, so **both** directed barriers exceed .325.

Every lower minimum must therefore be in one of the larger well boxes. There the transverse strict convexity proved above forces any transverse stationary point to be the one already in $P$. Thus these are the only two low wells in the central accessible component. The central minima are separated by at least $.42s$ in displacement and all other displacements vanish. A small starting cube, say half-side $10^{-5}$ around $(0,0,\pm.216079)$, lies in the corresponding basin. Indeed `constants` bounds the gradient norm at either center by .002, putting the true minimizer within .00004 by the lower Hessian bound. The radius-.0001 ball around it stays in the strongly convex slab and is forward invariant.

The same check bounds the Hessians at both minima in quadratic-form order between the diagonal matrices with entries $(189.7,189.7,87.18)$ and $(190.4,190.4,87.70)$. It evaluates the formula on the two radius-.00004 coordinate boxes and charges the off-diagonal absolute row sums to the diagonal. In particular $`\tfrac12|\log(\det H_+/\det H_-)|<.007`$. Normalizing by $s$ does not change this ratio.

### 7. From an open local configuration to an extensive count

A positive probability for one designed finite system would be insufficient. Here is a canonical-ensemble argument uniform in system size that also controls sample-to-sample fluctuations. It does not assume decay of correlations.

Partition into blocks of side $B_0$, of volume $v=B_0^3$. Call a block moderate if its occupancy $n$ lies in $[v/4,2000v]$. With probability at least $1-e^{-c_1 V}$, at least $V/(4000v)$ blocks are moderate. To prove this, first compare to normalized uniform labeled positions. The partition integral is at least

```math
 e^{-\beta_f(30000V+1)} V! (.02)^{3V}/V^V,\qquad \beta_f=1/.062 .
```

Place one label in each side-.02 cube centered at a unit grid site and permute the labels. Distances are at least .98, at most $5^3-1$ neighbors can interact, and $f(u)\le u^{-6}$ by its formula. The energy per particle is bounded by $`62(1.62/.98)^{12}<30000`$. Using $V!\ge (V/e)^V$, total energy over $10^5 V$ has exponentially small probability. On the other hand in a block with $`n>2000v`$, subdivide at side .1. By Cauchy-Schwarz the number of same-subcube pairs is at least $`(n^2/(1000v)-n)/2>n/2`$. Each costs over $`2\,10^6`$, since $`\sigma_{ij}>.6,\ r<.174`$. Nonnegative pair energies and the field bound then put less than $V/5$ particles in overfull blocks on the good energy event. Underfull blocks carry at most $V/4$. The claim follows by dividing the remaining mass by $2000v$.

For each moderate block, order labels deterministically. Group diameters into intervals of length $10^{-10}$. One bin has at least $v/(4\cdot10^{10})$ labels. Choose deterministically from it the central mobile, the six neighbors and the inner grid, and choose the outer pins from the remaining labels. The two sheets together need at most $6\cdot164^2+2+6\cdot320^2+2$ labels. There is no rarity assumption on the diameter sample. Prescribe the positions and marks above, putting the mobile in either stated starting cube. Put all remaining labels in that block in separate boxes of half-side .0001 on a .06 physical grid at least 4 from the block boundary and outside a concentric cube of half-side 10. There are more than $2000v$ such sites, for example by the lower count $(\lfloor(B_0-8)/.06\rfloor-1)^3-340^3$. Do not constrain these remaining marks. Call this rectangular event a success. Its definition, before imposing a splitting window, is independent of $I$. In particular the rules do not scan for a convenient value of the tilt.

Given the label sets in all blocks and all variables outside one block, the canonical position density inside is proportional to the exponential of minus $\beta_f$ times internal and crossing energy including its field. The normalizer is at most $e^{\beta_f}v^n$, since the interactions are nonnegative. On the prescribed boxes crossing energy is zero and all separations are bounded away from $h$, uniformly even for pins. Hence the internal energy has a finite uniform upper bound, for instance by $1+\binom{2000v}{2}$ times a common finite pair bound enlarged to at least one. The product of all box volumes apart from the tilt direction has a strictly positive uniform lower bound since $n\le2000v$, each width is bounded below and $s\ge.73$. The required marks also have uniformly positive probability. Integrating in the last pin's axial coordinate contributes at least $.73\cdot2|I|/7$ in physical length. Therefore every moderate block has conditional probability at least $p_0 |I|$ of success with splitting in $I$, for a constant $`p_0>0`$.

Color blocks by the three parities of their indices. Condition on the label assignment and select the color with the most moderate blocks. On good assignments it has at least $V/(32000v)$ such blocks. Conditional also on all positions and marks outside that color, the selected blocks are independent since their mutual separation exceeds the interaction range. The good assignment condition here is just the **number** of moderate blocks, not a bound on the realized energy. For independent indicators with summed means at least $m_0$, the chance of fewer than $m_0/2$ successes is at most $`\exp[-(1-e^{-1}-1/2)m_0]`$, by applying Markov to the exponential of minus their sum. This proves the lower tail in (1), even without the factor 8. Count successes of **all** colors for $M_V$. The constructed edges are incident to the same quenched minimum and distinct by the moving label. Taking conditional expectations gives the uniform expectation lower bound directly.

Here is also a regularity argument for the intensity, avoiding a lower bound on a partition integral for arbitrary exterior crowding. Freeze everything in the success event except $t$, before integrating with respect to the parent law. All criteria other than the window are constant throughout the tilt interval. Its unnormalized density $w(t)$ there is positive with uniformly bounded logarithmic derivative, as only a bounded number of terms vary and their arguments stay uniformly away from the core. Thus $w/\int w$ has a bounded maximum and Lipschitz constant, uniformly in $V$. By the Hessian bound and implicit differentiation $D'$ is uniformly Lipschitz as well, and $`|D'|>5`$. Pushing forward to signed $D$ gives a uniformly bounded, uniformly Lipschitz density on $`[-x_0,x_0]`$, proportional to $w(t(D))/|D'(t(D))|$. Average these conditional densities with the success probabilities, sum over blocks and divide by $V$. This proves the upper bound in (1) and, for the selected signed intensity $r_V$,

```math
 0<c'\le r_V(0)\le C',\qquad
 V^{-1}\mathbb E M_V((0,x])=\rho_V(0)x+O(x^2),\qquad
 \rho_V(0)=2r_V(0).
```

All constants are uniform, so any subsequential limit contains this absolutely continuous contribution. More precisely the selected densities have uniformly convergent subsequences on this interval, and any locally finite limit of the full measures dominates a corresponding selected limit. I do not assume uniqueness of the infinite-volume state.

For any fixed window of positive length the lower-tail conclusion survives conditioning on parent events of probability $`\exp[-o(V)]`$, by dividing the failure bound by that probability. For shrinking windows use $`\exp[-o(V|I|)]`$ when $V|I|\to\infty$. This says precisely what the argument offers for conditioning on a liquid. A restriction that exponentially penalizes these rare environments might remove them entirely. No lower bound uniform as pinning or core radius goes to zero is claimed.

### 8. Thermal weights and the leading entropy

Hold the prepared pins and connected sector fixed. At probe temperature $T$, thermally resample in that sector, then quench and take the Shannon entropy of the minimum label. A successful center can move throughout its accessible chamber. Resampling uses the entire accessible component. No other mobile can enter the outer sheet, so the configuration component splits as a product of the successful central components and a remainder. Energy separates up to constants and the quench acts independently on each factor. Their entropies therefore add, irrespective of the thermodynamics of the remainder. Which factors we count was decided in the preparation. Write $s_V^{\rm sel}(T)$ for their summed entropies divided by $V$.

The two low wells have basin integrals

```math
 Z_\pm=e^{-U_\pm/T}s^3(2\pi T)^{3/2}
          (\det H_\pm)^{-1/2}(1+o(1)).
```

The error is uniform. To justify this, take fixed small balls as in Section 6. The Hessians are uniformly continuous with a common modulus there and uniformly positive. After the displacement substitution $`q-q_\pm=\sqrt{T}\,z`$, Taylor's formula gives the Gaussian integrand on bounded sets, dominated by $\exp(-25|z|^2)$. Outside both balls there is a uniform positive energy clearance above the lower well, by compactness of the closed parameter ranges, the outer energy bounds, and uniqueness of the slab minima. For a **relative** estimate for the higher well, the same assertion holds in its own basin above its own energy. Indeed any path of gradient descent into that ball from outside must pass its boundary, where the quadratic lower bound gives a uniform excess over its minimum. All other minima have energy above 1.94, so their combined probability is exponentially small up to a polynomial factor.

For completeness the number of possible other minimum labels in one chamber is uniformly bounded for the generic fields used here. Subdivide according to the sides of the cutoffs, hard-core correction ranges and periodic polynomial pieces. There are boundedly many choices because chamber diameter and the number of nearby pins are bounded. In a piece, introduce an auxiliary distance $`r_j>0`$ per pin with equation $`r_j^2=|X-P_j|^2`$ in physical coordinates. Clear nonzero denominators in the three gradient equations. The square polynomial system has bounded dimension and degree and regular zeros at the stationary points by elimination of the auxiliary variables and nonsingularity of the Hessian. At a piece boundary either adjacent formula works by $C^2$ matching. Here is an elementary uniform bound. For $k$ equations in $k$ variables of degree below $d$, add $\varepsilon x_i^d$ to equation $i$. Any finite list of regular real roots persists for sufficiently small nonzero $\varepsilon$ by the implicit function theorem. Modulo the perturbed equations, replacing $x_i^d$ lowers total degree, so monomials with all exponents below $d$ span the quotient. Evaluations at distinct roots are independent by polynomial interpolation (products of separating affine factors). Hence every such list has length at most $d^k$. This proves the needed uniform entropy control without assuming that the chamber contains just two stationary minima.

With $`A=\tfrac12\log(\det H_-/\det H_+)`$ the log odds for $+$ against $-$ are $-D/T+A+o(1)$, with $`|A|<.007`$. In particular the energy-only binary probability error is at most $.007/4+o(1)$ by the logistic derivative bound. There is a stronger statement for the averaged entropy. Put

```math
 K(u)=\log(1+e^{-|u|})+\frac{|u|}{1+e^{|u|}} .
```

This is the binary entropy for log odds $u$. I obtain, uniformly in the indicated sizes,

```math
 \boxed{\displaystyle
 \mathbb E s_V^{\rm sel}(T)=\frac{\pi^2}{6}\rho_V(0)T+o(T).} \tag{2}
```

The result holds with the **same coefficient** if only the two energies are used. Write $s_V^{\rm bin}=V^{-1}\sum K(D/T)$ over the same successes, including all tilts. In fact as $T\to0,\ VT\to\infty$,

```math
 c_3 T\le s_V^{\rm sel}(T)\le c_4 T\quad\text{with probability tending to one},\qquad
 (s_V^{\rm sel}-s_V^{\rm bin})/T\longrightarrow 0
 \quad\text{in probability}. \tag{3}
```

To prove (2), retain the conditioning from the signed-density argument before averaging. The factor $A$ varies continuously with $D$ with a common modulus from the Hessian formula and the implicit minima. Up to the exponentially small remainder, integrate $K(D/T-A(D)+o(1))$ against that conditional density. Off $`[-x_0,x_0]`$ this is exponentially small. Substitute $D=Ty$. For bounded $y$ the density can be replaced by its value at zero and $A(Ty)$ by $A(0)$ uniformly, with tails controlled by a constant times $(1+|y|)e^{-|y|}$. The integral over the entire signed line is translation invariant. Expanding on the positive half-line gives

```math
 \int_{\mathbb R} K(y-A(0))\,dy
 =4\sum_{j\ge1}(-1)^{j+1}/j^2=\pi^2/3 .
```

The termwise integrals converge absolutely in sum. For the last evaluation, the power series for $\mathrm{Im}\log(1+r e^{ix})$ at $`0<r<1`$ tends to $x/2$ for $`0<x<\pi`$ and is bounded by $\pi/2$. Integrating gives $2\sum_{j\ {\rm odd}}j^{-2}=\pi^2/4$, which by separation of even terms gives the displayed alternating sum. Averaging and using the factor two from folding the signed density proves (2). Keeping only one sign without accounting for the shift would generally give a different coefficient.

For (3), use (1) with $x=T$ once $T\le x_0$. Every counted well contributes entropy bounded below by a constant since the magnitude of its log odds is at most $1+.007+o(1)$ and higher wells have negligible probability. For the upper bound and the difference, apply the eight-color conditioning of Section 7 separately to each color. Fix also all field coefficients. The contribution from each block is zero on failure, and on success depends only on that block because the center is isolated. The one-tilt calculation just given works conditionally on the assignment and exterior, with the same uniform bounds. Thus each unscaled block contribution has conditional expectation $O(T)$, and its difference from the binary contribution has conditional expectation $o(T)$, uniformly after multiplying by any conditional success probability. The contribution and its difference both have conditional second moment $O(T)$ by nonnegativity and the uniform bound on entropy for the two descriptions. Conditional independence gives variance $O(VT)$ for each color sum or difference. Chebyshev at scale $VT$, averaging and a union bound prove (3). This argument requires no self-averaging of the coefficient $r_V(0)$.

Thus the selected part has positive linear thermal weight in the entropy even though individual pairs have isolated levels and substantial barriers. The binary entropy prediction with these splittings is smooth at every positive $T$ by differentiating the bounded-energy kernel locally in $T$. It crosses over from this linear law to saturation for the two-level approximation. Replacing the splittings by a fixed finite alphabet bounded below by $`g>0`$ instead gives $O((1+g/T)e^{-g/T})$ for bounded numbers of such pairs per volume, since $K$ decreases on the positive axis. This rules out that approximation in relative error at low $T$ for this contribution. It neither establishes the position of a bend in the total configurational entropy nor identifies the entropy of individual inherent structures with that of collective glass states.

## Reproduction and limitations

Download [dataset2.zip](https://zenodo.org/records/7117711/files/dataset2.zip) from [F. C. Mocanu, Zenodo 7117711](https://zenodo.org/records/7117711). The original archive is 29,656,635 bytes. Its SHA-256 is `6ffe2b2c8086cbe83daac4d40316976f4e1115eccff0366a55427bfeb284c18d`. The eight original members have names `nebdf_0.{488,509,558,617}_{01200,05250}.csv`, one per combination. No extraction or conversion is needed.

~~~sh
mkdir -p raw
curl --fail --location --continue-at - --output raw/dataset2.zip https://zenodo.org/records/7117711/files/dataset2.zip
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py > verification_output.txt
~~~

The no-argument run reads `dataset2.zip` beside the script or in `raw/`. Supply `--raw-zip PATH` to select another location. The verifier requires the exact archive, checks its SHA-256 and eight CSV names, and rejects optimized execution. It uses standard-library Python, exact integer and rational inequalities, outward rounding and decimal parsing with inexact arithmetic trapped. The expected tables are regression checks. The verifier derives the printed observations and scores from the rows on every run.

* The replay prints both file lengths, matched keys, gross disagreements in the second file and primary screened count for each preparation temperature. It calculates both low-window histograms before excluding IDs. Counts of prepared glasses, including those with no surviving rows, are external denominators from Table I of Mocanu et al.
* Graph tuples give the numbers of glasses forcing at least 3, 4, 8 and 16 states in one coordinate, the maximum line size and a greedy edge-disjoint cycle count. The search excludes both endpoints of each close pair by comparing neighbors in energy order within each glass. For each displayed witness a separate check compares every witness ID with every other recorded ID in the same glass and rechecks the edges, window, loop inequalities and mergers. An additive rectangle must fail the obstruction test.
* For both probes the replay recomputes the catalog bound from the primary $W=.4$ graph and the full union of IDs. Scores and peaks are the sum and maximum of the per-glass bounds in units of $10^{-12}$ nat. The final means are rounded down to $10^{-8}$ nat per prepared glass.

The verifier checks finite certificates and the reported measurements. The limiting and probability arguments are analytic. In particular the unpinned catalog has unknown search completeness, numerical accuracy and basin free energies. In the pinned proof the two sheets exploit both the core and quenched positions. They would not persist by this argument in a freely relaxing soft liquid. Establishing typical rather than rare spectral weight in an unpinned size sequence, together with an entropy budget at the observed bend, remains open.

