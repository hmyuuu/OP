# PC-6114 · A displacement obstruction to sampling a supercooled liquid

**Partial result.** For two fixed, different temperatures I prove exponential loss of global overlap for three classes of hot-to-cold proposals, including a bounded-parameter, fixed-stage implementation of a Gaussian pair flow. The proof works directly in the interacting canonical continuum liquid. It needs no assumption about independent correlation volumes, phase uniqueness, a lognormal distribution of weights, or a residual divergence per particle.

For fixed bounds in these classes the *best possible order* of the population effective sample fraction is $`\exp[-\Theta(N)]`$. Both energy and heat capacity separately have at least exponential large-sample variance costs, even with independent exact hot samples. Stationary independence Metropolis also needs exponentially many proposals for a specified finite precision. The constants can be extremely small. These statements do **not** locate a crossover at 172 or 350, measure a speedup, or exclude other flow schemes. In particular there is no claim of a bound on the dynamics of the glass itself.

## 1. Model, sources and theorem

Write $P_0,P$ for the canonical position laws at inverse temperatures $`0<\beta_0<\beta`$ on the square two-torus of area $V=N/\rho$, at fixed $`\rho>0`$. Positions are labelled, types fixed. Use product uniform **probability** as reference, $`U=\sum_{i<j}v_{ij}(r_{ij})`$ with minimum-image distances, $`dP_b=Z_b^{-1}\exp(-bU)\,dx`$ for $`b\in\{\beta_0,\beta\}`$, with $P_0$ shorthand for $`P_{\beta_0}`$, $T=1/\beta$, and $k_B=1$. Conditions on the pair potentials are uniform in the labels and $N$.

* They vanish beyond a fixed range, are bounded on $r\ge r_0$ for each $`r_0>0`$, and satisfy $`v_{ij}(r)=(a_{ij}+o(1))r^{-12}`$ uniformly at zero, with $`0<a_*\le a_{ij}\le a^*<\infty`$. A bounded attractive well is allowed.
* There is a set of at least $\gamma N$ labels, $`\gamma>0`$, whose mutual coefficients lie in $`[a_-,a_+]`$ with $`\beta_0 a_+<\beta a_-`$. Call them marked. One species of positive fraction suffices. For a continuous diameter distribution in a fixed compact interval with a positive continuous core coefficient, one can partition the interval finely and take a most occupied bin. The constants may be made uniform over finitely many bins.

The [benchmark, §§II, III D, IV, V and Apps. A,C](https://arxiv.org/abs/2404.09914v2) uses a ternary mixture. Its cited [model supplement, §I, p. 7](https://arxiv.org/pdf/2210.16623v1#page=7) specifies a smoothed, truncated 12–6 interaction with $`a_{ij}=4\epsilon_{ij}\sigma_{ij}^{12}`$, range at most 2.5 and a bounded polynomial correction inside the cutoff. This satisfies the conditions, including the attractive part. A common change in pair-count convention just rescales every $a_{ij}$. For instance take $\rho=43/36$, $T_0=0.359$, $T=0.205$ below the reported crossover near $0.3$, and composition $20:11:12$ along $N=43m$ (the ratio in that supplement). The proof applies to other fixed compositions as well.

Let $Q$ be the output law from a fresh $P_0$ input. All parameter restrictions below are uniform over system sizes and training outcomes. One may condition on independent training. The following are sufficient classes, each including the identity.

1. **Displacement cap.** There is a matching preserving the marks from input to output with each distance at most $D$. The transformation can be randomized and globally coordinated. Here $D$ may depend on $N$.
2. **Fixed number of local stages.** At each synchronous step an update uses only the particle's own record and records within a fixed distance of its current position. Initial records are local to the individual particle and, apart from positions and fixed labels, have uniformly bounded size. The length moved and size of new internal data are bounded by a fixed polynomial in the local count and maximum local internal size (use relative positions or bounded periodic features). The rule may depend on labels, stage and $N$. Global parameters are fixed in advance. No global reduction of the input is allowed. There is no cap on moves in crowded configurations.
3. **Fixed explicit pair stages with decaying tails.** At each stage evaluate a sum of pair forces at current positions. New positions are the initial positions plus linear combinations of **that particle’s own** current and earlier force evaluations with fixed, uniformly bounded coefficients, reduced periodically. The number of stages is fixed. In planar coordinates each vector kernel $g$ satisfies

```math
   |g(z)|\le C e^{-c|z|},\qquad
   |g(z)-g(z')|\le C e^{-c|z|}|z-z'|\quad (|z-z'|\le1).
```

   Use a minimum image for each evaluation. This includes fixed explicit Runge–Kutta integration of fields with pair terms $`z\sum_l b_l\exp[-( |z|-m_l)^2/s_l^2]`$ for bounded coefficients, centers, number of terms and widths bounded above and away from zero. The displayed bounds follow by the mean value inequality, including at zero by Lipschitz continuity of the norm. See [Köhler, Klein and Noé, Eq. (1)](https://proceedings.mlr.press/v119/kohler20a.html) for the architecture cited by the benchmark. A list of Gaussian centers alone would not imply a hard cutoff.

**Theorem.** There is an event $A_N$ of output configurations such that for all sufficiently large $N$,

```math
             P(A_N^c),\ Q(A_N)\ \le e^{-\lambda_N}.                 \tag{1}
```

For fixed $D$ and for classes 2 and 3, $\lambda_N=cN$ with $`c>0`$. In class 1 one can take

```math
             \lambda_N=cN\exp[-C(1+D)^2]
```

whenever this expression tends to infinity. Thus even $D=o(\sqrt{\log N})$ gives an exponent $N^{1-o(1)}$. At least order $\sqrt{\log N}$ maximum motion is necessary for polynomial population overlap under a deterministic cap. Constants in the proof may change from line to line. They are independent of $N$.

Here $A_N$ means **few very crowded squares**. Hot samples have more such squares than cold samples, even if one lets each hot square expand a little before counting its marked particles. It is essential that the two probability estimates use the *same* minimum repulsive energy, since the temperatures may be arbitrarily close.

## 2. Canonical estimates used in the proof

Partition the torus into equal small square cells of side in $[1,2]$, with counts $n_j$. All estimates are uniform over such meshes, including refinements aligned with larger blocks. Each cell has a bounded number of neighbors within interaction range. Put $`W=\sum_{i<j}r_{ij}^{-12}`$, without truncation. Denote by $m$ the number of particles of a subconfiguration.

**Packing and stability.** Write $E_k$ for the minimum of $`\sum_{i<j}|x_i-x_j|^{-12}`$ for $k$ points of the unit square. The minimum exists by compactness with infinite cost at collisions. For $k\ge2$,

```math
             c k^7\le E_k\le C k^7.
```

For the lower bound divide into $\lfloor\sqrt{k/2}\rfloor^2$ subsquares. At least $k/2$ pairs share a subsquare, at distance at most $C/\sqrt{k}$. For the upper bound take a square grid and sum the convergent two-dimensional lattice tail at each point. In any minimizer all distances are at least $c/\sqrt k$. Indeed, for each point in turn, exclude disks of radius $c_0/\sqrt k$ around the others, leaving area at least $1/2$. Integration of $r^{-12}$ on the remaining region gives an average total interaction with the other points at most $C k^6$. The point cannot do worse at a minimum.

For every $`\delta>0`$ and any subset of particles,

```math
       \left|U-\sum_{i<j}a_{ij}r_{ij}^{-12}\right|
                       \le \delta W+C_\delta m,\qquad
       U\ge c\sum_j n_j^7-Cm.                                      \tag{2}
```

Indeed the error at small distances is at most $(\delta/2)W$. The rest is bounded by $`C_\delta\sum_j n_j^2`$ by summing a bounded, summable cell envelope for the remaining interactions, using $2uv\le u^2+v^2$. Within cells the packing bound gives $`W\ge c\sum_j n_j^7-Cm`$. Absorb the quadratic error using $n^2\le \epsilon n^7+C_\epsilon n$. This proves both claims. In particular $U\ge -Cm$.

**Insertion.** For $b=\beta_0$ or $\beta$, integration of the Boltzmann factor of one added particle against uniform probability is bounded below by a constant $`z>0`$, for *every* fixed configuration of up to $N-1$ others. Exclude disks of a sufficiently small fixed radius, leaving at least half the area by the fixed density bound. On what remains the average positive interaction is bounded by the integral of a bounded finite-range envelope times $2N/V$. Jensen's inequality gives the claim. Iteration gives $Z_b\ge z^N$. Thus for large enough $M$,

```math
 P_b\{\textstyle\sum n_j^7>MN\}\le e^{-cN},
 \qquad P_b\{U>t\}\le z^{-N}e^{-bt}.                               \tag{3}
```

In particular all fixed absolute moments of $U/N$ are uniformly bounded.

**Marginal estimate retaining almost all the repulsion.** For any $`0<\theta<b`$, the labelled marginal density $f_I$ of a subset of labels $I$, relative to uniform product probability, obeys

```math
                    f_I(x_I)\le C_\theta^{|I|}e^{-\theta U_I}.       \tag{4}
```

Here $U_I$ uses just pairs in $I$. We include the proof because a loss of a fixed fraction of $b$ could invalidate the comparison.

For fixed $N$ let $`M_*`$ be the maximum over label sets of the essential supremum of $`f_I e^{\theta U_I}/C^{|I|}`$, including the empty set. It is finite by the lower bound on every pair and finiteness of $N$. For nonempty $I$ take a most occupied cell of the pinned positions, with $r\ge1$ pins $J$. Let $B$ consist of that cell and its interaction neighbors. There are at most $C_0r$ pins there. Split the integral for $f_I$ according as fewer than $s=S+r$ unpinned particles lie in $B$, or at least $s$ do.

In the first part the energy increment from $J$ against the other pins, including pairs in $J$, is $`\Delta=U_I-U_{I\setminus J}\ge c r^7-C_1 r^2-C_1 r`$. Interactions with free particles cost at worst $-C_1 rs$. Integrating out $J$ at arbitrary positions would contribute at least $z^r$ by insertion. Consequently this part is bounded by $`z^{-r}e^{-b\Delta+bC_1rs} f_{I\setminus J}`$. After division by $`M_* C^{|I|}e^{-\theta U_I}`$ its contribution is at most

```math
             (zC)^{-r}\exp[-(b-\theta)\Delta+bC_1rs].
```

One can choose $\log C=C_2(1+S)$ to make this at most $1/4$ for every $r$, since $r^7$ dominates $r^2$.

For the second part use a union bound over $s$ additional labels in $B$ and apply the definition of $`M_*`$ to the enlarged marginal. The additional internal energy is $\ge c s^7-C_3 s$ by (2) since $B$ has bounded area. Cross terms against the pins are $\ge -C_3sr$ since only boundedly many cells of pins can interact with $B$. The divided contribution is at most

```math
             (C_4 C)^s\exp[-\theta(c s^7-C_3 s-C_3sr)].
```

Here $\binom Ns(|B|/V)^s\le C_4^s$ and an impossible choice gives zero. For $S$ large this is at most $1/4$ uniformly since $r\le s$ and $\log C=O(1+S)$. Thus no nonempty set can realize $`M_*>1`$. This proves (4).

A consequence needed for local stages is that for $B$ sufficiently large,

```math
 P_0\left\{\sum_{j:n_j>B}n_j>N e^{-c B^7}\right\}
                      \le \exp[-\tfrac12 N e^{-c B^7}].              \tag{5}
```

To see this, expand $`\prod_j(1+{\bf1}_{n_j>B}e^{n_j})`$, an upper bound on the exponential of the sum on the left. For each selected set of cells and exact counts $`l_j>B`$ there, choose disjoint lists of these labels in at most $`N^{\sum l_j}/\prod l_j!`$ ways. Apply (4) and (2) to the lists and integrate each position over its cell of area at most 4. Including $e^{\sum l_j}$ gives at most $`\prod_j \exp(C l_j-c' l_j^7)`$. Summing gives at most $(1+e^{-c''B^7})^{O(N)}$ for the expectation. Take $`0<c<c''`$ and use Markov's inequality.


## 3. A test by counting crowded squares

Choose $`\theta<\beta`$ sufficiently close to $\beta$, then small $`\delta,u>0`$, and constants $`a_h,a_c`$ so that

```math
  \beta_0(a_++\delta)(1-\delta)^{-12}
                 <a_h<a_c<\theta(a_--\delta)(1+u)^{-12}.             \tag{6}
```

Fix $K$ sufficiently large, and take integer $k\ge K$, with $k=o(N)$ or fixed. Use concentric squares of sides $\ell=\sqrt{k/K}$ and $(1+u)\ell$, one pair at the center of each reservoir block of side in $[h\sqrt k,2h\sqrt k]$. Take $h$ a sufficiently large fixed constant independent of $K$. To tile exactly use $\lfloor\sqrt V/(h\sqrt k)\rfloor$ blocks per direction and subdivide each into small cells of side in $[1,2]$. Color the blocks with at most nine colors so that same-color blocks are separated beyond interaction range, including periodically (greedy coloring with the eight touching neighbors). Put

```math
             F_k=E_k/\ell^{12}\asymp K^6 k,\qquad p_k=e^{-a_h F_k}.
```

**Cold upper bound.** For any $s$ specified blocks, the probability under $P$ that *each* larger square contains at least $k$ marked particles is at most $`e^{-s a_c F_k}`$. Indeed choose $k$ witnesses in each and apply (4). Different squares are separated beyond range. In each, by scaling and (2), their energy is at least $`(a_--\delta)F_k/(1+u)^{12}-C_\delta k`$. The choices and normalized volumes cost at most

```math
         \left[\frac{N^k}{k!}
                    \left(\frac{(1+u)^2\ell^2}{V}\right)^k\right]^s
                  \le (C/K)^{ks}.
```

Use $k!\ge(k/e)^k$, and absorb the linear terms in the strict slack of (6) by increasing $K$.

**Hot opportunities.** Except on a set of probability $e^{-cN}$, at least $b_0 N/k$ blocks, for some $`b_0>0`$, satisfy all of the following.

* At least $k$ marked labels and at most $M_1 k$ total labels have been assigned to the block.
* The sum of $n_j^7$ on the small cells of its eight neighboring blocks is at most $M_1 k$.

Indeed on the good event in (3), if $m_i$ are block counts then $`\sum m_i^7\le C_h k^6 N`$ by Hölder's inequality. Blocks with fewer than $k$ marks account for at most $N/(\rho h^2)$ marks. Take $h$ large enough that this is below $\gamma N/4$. Blocks violating either upper restriction number at most $`(C_h/M_1^7+8M/M_1)N/k`$. By Hölder their total count is at most $(C_h k^6 N)^{1/7}$ times this number to the $6/7$ power. Take $M_1$ large enough to leave at least $\gamma N/2$ marks in the qualifying blocks. Increase $h$ beforehand if needed for the fixed margins below.

Fix a color. Condition on block assignments of every label and all positions outside this color. The qualifications for this color are then determined, and positions inside different blocks of this color are conditionally independent by finite interaction range. In any qualifying block the probability that the smaller square has at least $k$ marks is at least $p_k$. The same lower bound holds if one also conditions the block to have all its small-cell counts $\le B$, for all sufficiently large $B$ independent of $k$ (after fixing $K$).

Here are details of this last estimate. Use independent uniform positions in the block as conditional reference. Including interactions with the exterior, the energy involving its $m$ labels is bounded below by $-C k$. Indeed (2) controls the internal energy and the negative cross terms are bounded in magnitude by $`C\sum n_i n_j`$ over adjacent internal and external cells within range. Absorb internal squares into seventh powers and use the neighboring restriction for external ones. The conditional normalizing integral, even with an extra count restriction, is at most $e^{Ck}$.

Prescribe $k$ specified marked labels near the minimizing sites in the smaller square. Use disjoint disks of radius $c_\delta/\sqrt K$ clipped to the square, small enough by the separation estimate that new distances are at least $(1-\delta)$ times the old ones. Allow all permutations. Place the remaining $m-k$ labels in disjoint disks on a grid in the block outside a fixed interaction margin of the small square, keeping **all** sites beyond interaction range from the exterior. There is area at least $c_h k$ available in a rectangular strip. Grid spacing and disk radius can be fixed positive constants depending on $h,M_1$ since $m\le M_1 k$. Allow their permutations too. These latter particles contribute at most $C k$ by separation. All small-cell counts are bounded by a constant depending on $K,h,M_1,\delta$. By (2) the energy is at most

```math
            (a_++\delta)(1-\delta)^{-12}F_k+C_\delta k.
```

The reference probability is at least

```math
       k!(m-k)!\,(c_\delta/K)^k c^{m-k}/(4h^2 k)^m
                         \ge \exp[-C_\delta k-k\log K],
```

using $k!(m-k)!\ge m!/2^m$. All constants here other than the small-cell cap can be taken independent of $K$. Equation (6) now gives the asserted lower bound. A fixed $K$ can satisfy both comparisons.

**From counts to separation.** Suppose in a color we have at least $b N/k$ eligible independent opportunities as above, with $`b>0`$ fixed. Except with probability $`\exp[-c(N/k)p_k]`$, at least $(b/2)(N/k)p_k$ succeed. This follows by applying Markov to $e^{-\sum I_j}$ for the success indicators, since $`1-e^{-1}>1/2`$. We use a union bound over the colors for the event that some color with enough opportunities has too few successes. This avoids conditioning on which color has the most opportunities.

In class 1 take $k=\lceil K(1+2D/u)^2\rceil$. Each successful square stays crowded in the larger square by the matching. Take $b\le b_0/18$. Let $A_N$ be the event of fewer than $s=\lceil(b/4)(N/k)p_k\rceil$ crowded larger squares. Under $P$, by the cold bound and $\binom Ms\le(eM/s)^s$ for $M$ blocks,

```math
             P(A_N^c)\le [C_b e^{-(a_c-a_h)F_k}]^s\le e^{-s}.
```

The last inequality holds by choosing $K$ sufficiently large once. Under $Q$ the hot bound applies. Since $(N/k)p_k\ge cN e^{-C(1+D)^2}$, this proves (1), absorbing fixed prefactors when the exponent diverges. The same test still works if up to $(b/8)(N/k)p_k$ particles fail the displacement bound, except for the probability of exceeding that allowance. Indeed each missing particle can spoil at most one successful block.

## 4. Allowing unbounded moves

We detail how to use the hot opportunities when a deterministic cap is unavailable. In this section all large auxiliary thresholds are fixed **before** letting $N$ grow. Write $\mathrm{poly}(B,R)$ for an upper bound $C(1+B+R)^d$ with finite constants depending only on the fixed rules, density and temperatures. A different bound may be used at each occurrence.

### 4.1 Finite communication range

Use interaction radius $R\ge1$ for a stage, enlarged if necessary. For class 2 this is fixed. For class 3 first truncate each force to distances $\le R$. We allow $R$ to grow as any fixed polynomial in the auxiliary threshold $B$ in this truncated case.

Flag initially every particle in a small cell of count $`>B`$. At each synchronous stage keep all flags and flag every previously unflagged particle with a flagged neighbor within $R$ at the start of the stage. Previously unflagged neighbors' records can be used in that stage even if they are about to be flagged. There are two deterministic estimates.

1. A particle still unflagged after a stage has stayed within $D_B=\mathrm{poly}(B)$ of its start, uniformly over all stages. Its stored data needed for further steps are polynomially bounded. For the truncated class 3 **these bounds are independent of $R$**. Indeed if the previous bound is $d$, then the current unflagged population in any unit square is at most $C B(1+d)^2$ by tracing initial positions. In class 2 this bounds the available local count up to a fixed factor, and the assumed polynomial bound gives the next step. In class 3 summing the exponential envelope in shells bounds the entire force from unflagged particles by $C'B(1+d)^2$ regardless of cutoff. A particle remaining unflagged sees only these terms. Bounded linear combinations preserve a polynomial bound through finitely many stages. The induction starts at displacement zero.
2. Each flag can add at most $C B(1+D_B+R)^2$ flags at one stage by the same count argument. Therefore, if there were $m_0$ initial flags, at most $\mathrm{poly}(B,R)m_0$ particles are ever flagged. The positions of flagged particles themselves need satisfy no bound.

Take $k=\lceil K(1+2(D_B+1)/u)^2\rceil$, polynomially bounded in $B$ independently of the truncation radius. Use the same aligned mesh for the flags and the reservoir argument. For a given color, reveal the assignments and exterior as before. Also reveal which blocks of that color have any cell of count $`>B`$, and all positions in those blocks. The other blocks of the color have independent conditional distributions restricted by the count cap.

Some of these remaining blocks will be discarded. For a trajectory with $J$ stages draw neighborhoods of radius

```math
                  L_*=(J+3)(2D_B+2R+4)
```

around each flagged position at each stage, including the initial and final times when flagged. Discard every remaining block intersecting these neighborhoods. This discards, including the initially overfull blocks, at most $\mathrm{poly}(B,R)m_0$ blocks, by the area bound for a grid of blocks of side at least one.

**Why selection preserves the conditional law.** For any realized path replace *all* the retained blocks' positions arbitrarily subject to their assignments and small-cell caps. Initial flags and flagged records are unchanged. By induction at stage $t$, every changed record or position belongs to a still unflagged particle whose initial position is within $t(2D_B+R+1)$ of the union of replaced blocks. Its old and new current positions are within $D_B$ of its start. Such a particle cannot be within $R$ of any currently flagged particle in either path, by the chosen margin. Thus flagged records update identically, newly flagged identities agree, and the records of those newly flagged also agree. For the last assertion a newly flagged particle is within $R$ of an old flag, and even its $R$-neighborhood cannot meet changed positions, by the extra margin. Any other particle acquiring a changed record must itself have changed or neighbor a changed position in one trajectory, giving the induction radius at $t+1$. This also covers stored earlier forces. Consequently the flagged positions and the set discarded remain identical. For any specified retained set, the event of selecting exactly that set is therefore constant in the retained coordinates given the rest, on the conditional product support. By integrating first in those coordinates, the retained blocks still have the claimed conditional product law after revealing the discarded set and its positions. No independence of the trajectories is assumed.

By (5), except with probability $e^{-c_B N}$, the discarded count in each color is bounded by $\mathrm{poly}(B,R)N e^{-c B^7}$. For sufficiently large $B$ this is less than $(b_0/18)N/k$, since $R$ is fixed or polynomial in $B$. Hence on the good count event some color retains at least $bN/k$ qualifying blocks with $b=b_0/18$. Apply the conditional tail bound of §3 separately in each color, **without conditioning on the good count event**. All particles initially in retained blocks stay unflagged. The $k$ marked witnesses there move by at most $D_B$ and there is one unit of extra displacement margin. This proves (1) for class 2 and for the truncated pair stages with the indicated choices. Importantly, this argument only had to clear enough *opportunities* of contamination. Their success probability $p_k$ can be much smaller than $e^{-cB^7}$.

### 4.2 Removing the truncation

Couple the full and truncated maps by identical input. The following second use of (5) controls the exceptional fraction to the smaller scale required **after** success. Use a higher threshold $H$ for initial flags. Propagate a common flag set by proximity within $R$ to a flag in **either** trajectory at each step.

In the full trajectory a distant flag could exert an arbitrarily large aggregate force. To handle this, additionally flag a previously unflagged center whenever the sum of the envelopes $C e^{-c r}$ over already flagged particles at distances $`>R`$ in the full trajectory exceeds 1. This rule is only for comparing the paths, without any conditional resampling. A remaining center has at most 1 additional force from distant flags. Thus the preceding displacement and unit-square occupancy induction for common unflagged particles gives bounds $\mathrm{poly}(H)$ independent of $R$. Each previous flag contributes at most $\mathrm{poly}(H)e^{-c'R}$ summed over such candidate centers beyond $R$, by summing over unit squares (use the pre-step unflagged bound). The additional rule therefore still leaves at most $\mathrm{poly}(H,R)m_0'$ flags in total, where $m_0'$ counts initial flags at threshold $H$.

For clarity, the sum over remaining particles of the final torus distances between the two outputs is at most

```math
                       \mathrm{poly}(H) N e^{-c'R}.            \tag{7}
```

To verify this, let $d_i$ be current distances between the paths for particles unflagged before the step. For a remaining center $i$ and a previously unflagged neighbor $j$, the difference of the full kernel in the first path and the truncated kernel in the second is bounded by

```math
 C'(e^{-c' r_{ij}}+e^{-c' r'_{ij}})(d_i+d_j)
       +C'e^{-c'R}\big({\bf1}_{r_{ij}>R/2}+{\bf1}_{r'_{ij}>R/2}\big)
                          (e^{-c' r_{ij}}+e^{-c' r'_{ij}}).
```

Here $r,r'$ are the two distances and $`c'>0`$ is decreased as needed. If $`d_i+d_j\ge1`$, use the envelope alone. Otherwise use local Lipschitz continuity for the full kernels and bound the omitted tail. A change of minimum-image branch in these short moves can occur only at distances at least $`\sqrt V/2-1>R`$ for sufficiently large $N$, and is covered by the tail. Summing the first term uses both row and column sums of the envelopes, bounded by $\mathrm{poly}(H)$ from unit-square counts. The second term sums to $\mathrm{poly}(H)N e^{-c'R}$. Already flagged neighbors contribute only the full distant tail for remaining centers, bounded in total by the same estimate. The sum of new force differences is thus at most $`\mathrm{poly}(H)(\sum_i d_i+N e^{-c'R})`$. The position updates use bounded linear combinations of these and earlier force differences, with a decreasing unflagged set. Induction from identical inputs proves (7).

Choose $H=B^a$ with a fixed integer $a$ large enough that $H^7$ grows faster than the polynomial upper bound for $k(B)$, and $R=H^8$. This order is consistent with §4.1 because its displacement bound did not depend on $R$. By (5), the number of particles flagged in the comparison plus those differing by more than one unit is at most

```math
       N\left[\mathrm{poly}(H,R)e^{-cH^7}
                    +\mathrm{poly}(H)e^{-c'R}\right]
                       < (b/8)(N/k)p_k
```

except with probability $e^{-c_H N}$ for sufficiently large fixed $B$. Here $-\log p_k=O(k)$ for fixed $K$. Only that many successful blocks can be lost. The test from §3 now proves (1) for the full class 3. The proof uses the actual output law. It does not identify a discretized divergence integral with the exact Jacobian of a numerical integrator.


## 5. Consequences for the actual observables

Let $\mu=E_P U$, $\sigma^2=\mathrm{Var}_P U$, $e=\mu/N$, $c_V=\beta^2\sigma^2/N$. These are configurational quantities as in Eq. (2) of the benchmark. Use

```math
         Y=(U-\mu)/\sqrt N,\quad v=E_P Y^2,\quad
         f_1=Y,\qquad f_2=Y^2-v.
```

An error of $\varepsilon_1$ in scaled mean and $\varepsilon_2$ in scaled variance means absolute errors $\varepsilon_1/\sqrt N$ in energy per particle and $\beta^2\varepsilon_2$ in specific heat. For total energy the first error is $\sqrt N\varepsilon_1$. The analysis keeps the two tolerances separate.

### 5.1 The energy distribution has width at least of order $\sqrt N$

There is a constant $`d>0`$ such that for large $N$ every interval of length $d$ has $P$-probability at most $1/8$ for $Y$. To show this, repeat the qualifying-block construction under $P$ with fixed $k$ large enough for a roomy block, and a color with many qualifying blocks. In each qualifying block prescribe two labels in a central isolated region and put all other labels on separated sites away from the boundary and outside the interaction margin of that region. Two disjoint choices of small disks for the two labels give two ranges of pair energies separated by at least one unit, uniformly in their types. Use a fixed distance bounded away from zero for one choice and a sufficiently small positive distance for the other. These sets have fixed positive volumes. The conditional density relative to block-uniform probability on each such product set is bounded below by a constant, by the same energy and denominator bounds as in §3, now with $k$ fixed.

Consequently the conditional law contains a mixture component of probability $`p_*>0`$ in which the other sites are sampled uniformly in their disks, and an independent fair bit chooses between the two pair placements, each uniform on its prescribed disks. This follows by subtracting a small constant times this density. Use independent mixtures across blocks. Except with exponentially small probability at least $cN$ of these bits are available by the same exponential lower tail estimate. One may fix a color before conditioning and bound the event of a short interval **and** many qualifying blocks of that color, then sum over at most nine colors, adding (3) for the event that none qualifies.

Given the other randomness, including both possible placements in each active block, the energy is a constant plus a sum of $m\ge cN$ independent fair bits with multipliers at least one. Subsets giving energies in an interval of length less than one form an antichain under inclusion. A uniformly permuted chain of initial segments hits at most one of them and hits any particular $j$-subset with probability $1/\binom mj$. Thus their fraction is at most $\binom m{\lfloor m/2\rfloor}/2^m\le C/\sqrt m$ (for $m=2l$ use $\prod_{i=1}^l(1-1/(2i))\le(l+1)^{-1/2}$, and the odd bound follows from the preceding even one). Cover an interval of length $d\sqrt N$ by at most $2d\sqrt N+2$ shorter intervals. Take $d$ small enough even after summing over colors. This proves the claim.

In particular there are constants $`v_*>0`$ and $`a>0`$ such that

```math
             v\ge v_*,\qquad P(|f_i|\ge a)\ge 3/4,\quad i=1,2.       \tag{8}
```

Indeed the set $`|Y^2-v|<a`$ lies in at most two intervals each of length $\le\sqrt{2a}$ on its respective half-line. We also have $`\mathrm{Var}_P f_1=O(N)`$ and $`\mathrm{Var}_P f_2=O(N^2)`$ by (3). No assumption of an extensive heat capacity enters the lower bounds.

### 5.2 Importance weights and the cost of precision

Assume $P\ll Q$, as required for exact reweighting, and write $w=dP/dQ$. Let $`\mathcal H=\int\sqrt{dP\,dQ}`$ be the affinity, and $\eta=1/E_Q w^2$ the population effective sample fraction, interpreted as zero for an infinite second moment. For iid proposals the empirical Kish fraction converges almost surely to $\eta$ by the law of large numbers, using bounded truncations for the infinite case. Splitting at $A_N$ and using Cauchy–Schwarz gives

```math
 \mathcal H\le 2e^{-\lambda_N/2},\qquad
 \eta\le\frac{e^{-\lambda_N}}{(1-e^{-\lambda_N})^2},\qquad
 V_i:=E_Q[w^2 f_i^2]\ \ge\
              a^2(3/4-e^{-\lambda_N})_+^2 e^{\lambda_N},\quad i=1,2,    \tag{9}
```

with $a$ from (8). Indeed use $`E_P[|f_i|{\bf1}_{A_N}]\le\sqrt{Q(A_N)V_i}`$. This step is what lets one draw conclusions for both observables.

For $n$ independent proposals use normalized weights to estimate the mean and the plug-in variance. Denote their scaled errors by

```math
    D_1=\frac{\sum wY}{\sum w},\qquad
    D_2=\frac{\sum wY^2}{\sum w}-D_1^2-v .
```

In the ordinary positive-density setting $`0<w<\infty`$ almost surely, for fixed $N$,

```math
                    \liminf_{n\to\infty} n E D_i^2\ \ge V_i.         \tag{10}
```

When the joint second moments of $(w,wY,wY^2)$ are finite, the iid central limit theorem and expansion at $(1,0,v)$ give the same $V_i$ as the asymptotic Gaussian variance. The squared mean term has zero derivative there. Equation (10) is useful even without those moment assumptions.

Here is a proof of (10). For finite risk, orthogonal projection onto the sum of centered functions of individual observations gives $`E D_i^2\ge n\mathrm{Var}(E[D_i\mid X_1])`$ by independence and symmetry. Infinite risks need no estimate. For two fixed first observations $x,x'$ with positive finite weights and finite energies, use the same $n-1$ remaining observations. The expected difference of the errors multiplied by $n$ converges to
$`w(x)f_i(x)-w(x')f_i(x')`$. Indeed, let $S$ be the remaining sum of weights, $m,t$ their normalized first and second moments. Adding $x$ changes the mean by $b_x(Y(x)-m)$ and the variance by

```math
           -b_x(t-m^2)+b_x(1-b_x)(Y(x)-m)^2,\qquad
           b_x=w(x)/(S+w(x)).
```

On $S\ge(n-1)/2$, apply the law of large numbers and uniform integrability, since the scaled changes are bounded by a constant depending on $x$ times $1+\sum_{\rm rest}wY^2/(n-1)$. Averages of iid integrable variables are uniformly integrable by truncation. On the complement bound the absolute scaled *updated* errors by $`C_x n(1+\sum_{\rm rest}w Y^2)`$ using $S+w(x)\ge w(x)$. The expectation there tends to zero. In fact a sum of $n-2$ of the remaining weights falls below $(n-1)/2$ with exponentially small probability by the Laplace transform at a small positive argument ($`E e^{-tw}=1-t+o(t)`$). Omit the factor's own observation for each summand and use independence. These arguments apply equally to $x'$. Finally write the variance of the conditional expectation as half the expected squared difference for independent $x,x'$ and apply Fatou's lemma. The difference limit has half second moment $V_i$ since $`E_Q wf_i=0`$, also in the infinite case by fixing one finite value and integrating the tail. This proves (10).

A useful sharp check at **any** size uses the natural relative scales $Z=(U-\mu)/\sigma$, $Z^2-1$. For $W_2=1/\eta$,

```math
  \max\{E_Q w^2 Z^2,\ E_Q w^2(Z^2-1)^2\}
                  \ \ge\ \frac{3-\sqrt5}{2} W_2 .                   \tag{11}
```

For finite $W_2$ apply Jensen to $x=Z^2$ under $w^2dQ/W_2$ and minimize $\max(t,(t-1)^2)$ over $t\ge0$. For infinite $W_2$ use $x+(x-1)^2\ge3/4$. The constant cannot be improved for arbitrary laws. Take a symmetric target with $Z^2$ equal to $t=(3-\sqrt5)/2$ or $2-t$, each with probability $1/2$, and symmetric proposal mass $\epsilon$ on the first pair and $1-\epsilon$ on the second. As $\epsilon\downarrow0$ the two ratios to $W_2$ both tend to $t$. This joint check alone cannot establish the individual bounds (9).

**Work convention.** Write $C_{\rm set}$ for training, generation of training data and initialization, counted once per fit, and $C_{\rm draw}$ for one fresh independent hot input plus forward map, energies, exact weight and any amortized generation overhead. With these costs the total is $`C_{\rm set}+n C_{\rm draw}`$. The population effective samples per work are $`n\eta/(C_{\rm set}+n C_{\rm draw})`$. At fixed $N$ and along diverging budgets meeting both RMS tolerances, (10) requires for every $`\xi>0`$ and sufficiently large $n$

```math
        C_{\rm set}+ nC_{\rm draw}
        \ \ge\ C_{\rm set}+C_{\rm draw}
           \max_{i=1,2}\frac{(1-\xi)V_i}{\varepsilon_i^2}.          \tag{12}
```

For infinite $V_i$ use any finite lower substitute. For fixed rules the large-sample work coefficient therefore grows at least exponentially if a draw costs at least a constant. This is an iterated precision-then-size statement. One cannot infer a finite- $n$ RMS bound for self-normalized sampling simply by substituting a population ESS into an iid error formula.

### 5.3 Independence Metropolis–Hastings

Consider fresh independent $Q$ proposals and the stationary chain with target $P$, assuming equivalent laws. Its mean acceptance $\bar\alpha$ satisfies

```math
       \bar\alpha=\iint\min(w(x),w(y))\,dQ(x)dQ(y)
                         \le\mathcal H^2\le4e^{-\lambda_N}.
```

In $n$ recorded consecutive states the probability of even one acceptance is at most $(n-1)\bar\alpha$. Thus, for $n\le e^{\lambda_N}/16$, the scaled mean has absolute error at least $a$ with probability at least $1/2$ by (8), and the scaled variance estimate is zero with probability at least $3/4$, incurring error $`v\ge v_*`$. For example RMS tolerances $`a/2,v_*/2`$ require more than $e^{\lambda_N}/16$ states even with a free stationary start. Multiply the proposal count $n-1$ by its cost including the prior and add setup and initialization. The actual plug-in estimator is covered by this finite-budget argument.

More concretely, specify energy RMS error at most **one tenth of the equilibrium standard deviation** ($\sigma/10$ for total energy or $\sigma/(10N)$ per particle) and specific heat RMS error at most **10 percent of $c_V$**. Write $J_n$ for the event of any acceptance and $`p_n=\min(1,4(n-1)e^{-\lambda_N})`$. The two mean square errors divided by their respective squared natural scales are bounded below by

```math
    E[D_1^2]/v \ge 1-\sqrt{E_P Y^4}\sqrt{p_n}/v,\qquad
    E[D_2^2]/v^2 \ge 1-p_n ,
```

where $D_i$ now refer to the unweighted chain. Indeed on $J_n^c$ the errors are $Y(X_0),-v$, and Cauchy–Schwarz bounds the omitted second moment on $J_n$. By (3),(8), reaching the energy tolerance alone requires $n-1\ge c e^{\lambda_N}/N^2$, and reaching the specific heat tolerance requires $n-1\ge 0.99 e^{\lambda_N}/4$. These are separate lower bounds for fixed relative precisions.

For any centered observable $f$ with finite fourth moment and variance $`s^2>0`$, the lag- $l$ autocorrelation obeys

```math
       1-\rho_l=\frac{E(f(X_l)-f(X_0))^2}{2s^2}
                \le \frac{2\sqrt{E_P f^4}}{s^2}\sqrt{p_{l+1}} .
```

The difference vanishes without an acceptance, so the bound follows by stationarity and Cauchy–Schwarz. In particular the correlations for both $f_i$ tend to one for every polynomial lag when $\lambda_N=cN$, by (3),(8).

Summing the correlations gives a further bound in terms of the importance moments. Write $`s_i^2=E_P f_i^2`$. With integrated autocorrelation defined by $`1+2\sum_{l\ge1}\mathrm{Corr}(f(X_0),f(X_l))`$,

```math
                          \tau_i\ge 2 V_i/s_i^2-1.                  \tag{13}
```

For the heat capacity this is the autocorrelation of the centered squared fluctuation, its linearized observable. To prove it, write the reversible transition operator $K_M$ as the sum of multiplication by $1-\alpha(x)$ and the accepted-move operator. The latter has nonnegative quadratic form since $`\min(w(x),w(y))=\int_0^\infty{\bf1}_{w(x)>t}{\bf1}_{w(y)>t}\,dt`$. Thus $K_M$ is positive semidefinite and $I-K_M\le\mathrm{diag}(\alpha)$ in quadratic forms. For $`0<r<1`$ use

```math
 \langle f,(I-rK_M)^{-1} f\rangle
       =\sup_g(2\langle f,g\rangle-\langle g,(I-rK_M)g\rangle)
       \ge E_P\frac{f^2}{1-r+r\alpha}.
```

The identity follows by completing the square, with convergence of the inverse series since the stationary Markov operator is a contraction by Jensen. Let $r\uparrow1$ using nonnegative correlations (even powers by squaring, odd powers by positivity). Since $\alpha(x)\le1/w(x)$ the right side tends to at least $E_P wf^2$. Doubling and subtracting the lag-zero term proves (13), allowing infinity. The integrated variance is the limit of $n$ times the stationary sample-mean variance by the triangular covariance sum. In particular both autocorrelation times are at least $\exp(\lambda_N)/\mathrm{poly}(N)$ up to constants for large $\lambda_N$.

### 5.4 Sharp order and the MD comparison

For the identity flow $Q=P_0$, (2) and insertion give

```math
        w=(Z_{\beta_0}/Z_\beta)e^{-(\beta-\beta_0)U}\le e^{C N}.
```

Hence $\eta\ge e^{-C N}$ and $`V_i\le e^{C N}s_i^2`$. The independence chain dominates $e^{-C N}P$ at every point, by the acceptance formula. Subtract this refreshment component and normalize the remainder to a stationary Markov kernel. On centered functions the norm is then at most $1-e^{-CN}$, giving $\tau_i\le 2e^{C N}$. Thus the exponential order for the best overlap and variance coefficients within each fixed class is sharp in proposal count. Even for the mean-square version of the importance upper bound, on $\sum w\ge n/2$ use the second moment of the centered weighted sums, and for the squared mean term use $E(\sum wY)^4=O_N(n^2)$ by expansion. On the complement the denominator lower-tail probability decays exponentially in $n$ at fixed $N$, and the two estimates are bounded by polynomials of $`\max_j |Y_j|`$ with all moments under $P_0$. Cauchy–Schwarz makes this contribution negligible. This gives $`\limsup n E D_i^2\le C V_i`$ with an absolute factor.

If a stationary MD comparison with step cost $C_{\rm MD}$ has summable correlations, its corresponding linearized variance costs per unit inverse squared error are $`C_{\rm MD}s_i^2\tau_{{\rm MD},i}`$, with equilibration cost added separately. This follows from the same covariance sum. If these costs and equilibration are subexponential in $N$, then at fixed temperature the classes above with fixed bounds cannot sustain a large-sample precision advantage over such MD. For the plug-in MD variance this comparison presumes negligible higher-order mean-estimation error on the scale considered. There is no proof here that conventional MD in this liquid satisfies those conditions. Charging for training or prior generation can only increase the work lower bounds. Correlated prior draws, local Metropolis corrections, mixtures with target dynamics, growing depth, or an exact continuous-time ODE with unbounded propagation need separate analysis.


## 6. A fixed-accuracy obstruction from collisions

The next refinement addresses a limitation of (10). It applies to a **subclass** of class 3. It gives a lower bound on the entire range of small budgets for self-normalized energy, with no limit in precision and no tail assumption on the weights.

Suppose there are finitely many species with positive limiting fractions, pair rules depend only on species, the kernels and update coefficients are fixed across sizes and the kernels are locally continuously differentiable with the stated envelope bounds. Use the planar rule on an isolated fixed finite list of $m$ particles. Suppose some collision-free input makes the final relative vector of two of these particles zero, and the derivative of this vector with respect to two input coordinates is nonsingular there. Call this the isolated collision condition.

**Claim.** For any fixed $`M<\infty`$ there is $`c_M>0`$ such that for sufficiently large $N$

```math
                          Q(U/N\le M)\le e^{-c_M N}.                 \tag{14}
```

In particular for $`M>\sup_N E_P(U/N)+\varepsilon`$ (finite by (3) for the sizes considered), any nonnegative normalized weighting of up to $\exp(c_M N/2)$ such proposals overestimates $e$ by at least $\varepsilon$ except with probability $\le e^{-c_M N/2}$, by a union bound. It need not be independent across proposals for this implication if the marginal bounds hold. Thus the joint task including energy fails at those budgets. There is no assertion of a separate finite-budget heat-capacity bias here.

**Checking the condition.** For example consider a single explicit position update with pair kernels $`g_{ij}(z)=z\phi_{ij}(|z|)`$, including the step size in $\phi$. If $`1+\phi_{12}(0)+\phi_{21}(0)\ne0`$ and $`\phi_{13}(r)\ne\phi_{23}(r)`$ for arbitrarily large $r$, the condition holds. Put particles 1 and 2 initially together and particle 3 at distance $r$. The output gap is nonzero and tends to zero. Vary the first particle's initial two coordinates. On a small disk the gap map approaches in $C^1$ the isolated two-particle gap, whose derivative at the origin is the nonzero scalar above times identity. For sufficiently large $r$ it has a regular zero near, but different from, the origin. Explicitly, with $L$ the limiting derivative, the map $x\mapsto x-L^{-1}\mathrm{gap}(x)$ has derivative norm below $1/2$ on a fixed small closed disk and takes its center within half its radius. Its iterates converge by geometric summation to a fixed point. The same test works with several stages if the limiting derivative is invertible and the coincident pair splits for arbitrarily distant third particles. Applying this test to a trained rule requires its actual weights.

### 6.1 Availability of prescribed species

Use blocks as in §3 but now require the $m$ prescribed species in each qualifying block, with the same upper restrictions. We show there are at least $cN/k$ such blocks with probability $1-e^{-c_kN}$ under $P_0$, where $c$ is independent of sufficiently large fixed $k$. This step is needed because block assignments are conditioned on later.

Ignore labels temporarily. Except with probability $e^{-cN}$, $W\le C N$ by (2),(3), and the small-cell seventh-power sum is bounded as in (3). Call a site usable if $`\sum_{j\ne i}r_{ij}^{-12}\le C_0`$. Take $C_0$ fixed so large that the number of unusable sites is less than one quarter the smallest species count, by summing over sites. The block count argument of §3, with usable sites counted as marks, gives at least $c' N/k$ blocks with $k$ usable sites and both upper restrictions. These choices are determined by the unlabeled geometry.

Select $\lfloor c''N/k\rfloor$ such blocks and $m$ usable sites in each by geometry, using a sufficiently small constant $c''$. To each group of $m$ sites attach $m$ other distinct usable sites chosen by uniform sampling without replacement from outside **all selected sites**, independently of labels. Even conditional on an initial assignment of every label, at each group the donor labels have probability bounded below by a positive constant of supplying the prescribed list in order. Indeed throughout this procedure only a small fixed fraction of the smallest species count is excluded or used. The exponential success bound of §3 holds also for successive conditional lower bounds by iterating the conditional expectation of $e^{-I_j}$. Thus with exponentially high probability at least a fixed fraction of the groups have the requisite types among their combined $2m$ sites.

Now condition on geometry, grouping, labels elsewhere and the unordered sets of labels in each group. Within these sets permutations have relative weights given by the hot Boltzmann factor, by symmetry of the reference measure. Changing one group's permutation changes the energy by at most a constant, uniformly over other groups. Indeed $`|v_{ij}|\le C r_{ij}^{-12}`$ and each selected or donor site is usable. Hence in each group having the types, even conditional on all other permutations, the desired types occupy its selected sites with probability at least $e^{-C\beta_0}/(2m)!$. Iterate the same conditional tail estimate. A successful group provides a distinct qualifying block, independently of whether donor sites also occur in these blocks. The resulting count conclusion is about the original configuration alone, so auxiliary random grouping can be integrated out.

### 6.2 Protecting many near collisions

Use the truncation proof of §4 with the cutoff smoothly tapered between $R-1$ and $R$ with uniformly bounded derivative, equal to one below and zero above. All previous estimates hold with changed constants since the additional omitted terms are at distances at least $R-1$. Use $B$ for the first flag threshold. Choose $k$ growing as a sufficiently high fixed power of $B$ so that the block side is much larger than $D_B+1$ and $\sqrt k$ dominates $\log B$. Take $H,R$ as in §4.2 with $H^7$ growing faster than $k\log k$. All are polynomial in $B$ and then fixed. Further color the blocks so that those of one color are separated by more than $`4L_*+4h\sqrt k`$. This costs at most $\mathrm{poly}(B,R,k)$ colors by greedy coloring. Use §4.1 on each color. By §6.1 and (5), for sufficiently large $B$ some color has at least $N/P_B$ retained qualifying blocks, except with exponentially small probability in $N$. Here and below $P_B$ denotes a positive polynomial upper bound in $B$, allowed to increase between occurrences. The factor from the number of colors is polynomial, while the discarded fraction is at most a polynomial times $e^{-c B^7}$.

For each color condition as in §4.1. The truncated outputs of the prescribed particles in each retained block depend only on its own remaining random input and the fixed exterior. Indeed, varying any other retained block alone cannot propagate a changed record to this block in $J$ stages, by the induction radius there. The corresponding events are therefore independent conditionally.

Place a specified list of the $m$ labels near the isolated input translated to the block center. Restrict the other labels to grid disks in an outer strip at distance $\ge c_h\sqrt k$ from the center and beyond interaction range from the boundary. Such a strip and fixed positive disk sizes exist by the same count bound as before. The conditional reference volume cost of these restrictions, including restricting the list to a small fixed coordinate box, is at worst $e^{-C k\log k}$ even without permutations. The new initial configurations respect the small-cell cap for large $B$ by fixed separation within the list and on the grid. Their conditional density relative to uniform in the block is at least $e^{-Ck}$, from the denominator bound of §3 and the internal energy bound by fixed separation. This density statement holds throughout the indicated box and disks.

For all these inputs the isolated list's truncated gap map is a uniformly small perturbation of its planar gap, with Lipschitz constant at most $P_B$ as a function of the two varying coordinates. Here are details. No flagged particle can be within $R$ of the list at evaluation times by the selection margin. Other unflagged particles initially outside the central region have moved by at most $D_B$, so their aggregate force on each list particle is bounded by $\mathrm{poly}(B)e^{-c\sqrt k}$ from the shell sum. Induction on the fixed stages, using the isolated kernels' local Lipschitz bounds and bounded isolated trajectories on the box, gives uniform convergence of the gap. For the Lipschitz estimate, only unflagged records can change. Along a line segment of the two variables inside the box the flag sets and flagged records remain fixed. At each stage each changing sum has at most $C B(1+R+D_B)^2$ unflagged neighbors, with uniformly bounded derivatives for the tapered kernels. Bound the derivative by this polynomial times twice the largest previous position derivative and propagate the bounded linear combinations. The cutoff is below half the box period for large $N$, so it avoids all image-branch discontinuities. One can equivalently lift the positions near the list to the plane.

To see explicitly that a zero survives without any derivative convergence, recenter the two variables at the isolated zero and multiply the output by the inverse isolated derivative. On a sufficiently small disk of radius $r_0$, for all remaining list coordinates in a sufficiently small fixed box, the resulting map differs from the identity by less than $r_0/4$ by differentiability and continuity. The full truncated perturbation keeps this below $r_0/2$. Such a continuous map has a zero inside the disk. One elementary proof assumes there is no zero and takes the winding number on concentric circles. For a nonvanishing map on the closed disk, the minimum modulus is positive. Subdivide the angle uniformly so finely that on each arc, for every radius, the image varies by less than half that minimum. The sum of the successive principal arguments of endpoint ratios divided by $2\pi$ is an integer by telescoping, continuous in radius, hence zero as at radius zero. On the boundary the straight interpolation with the identity avoids zero by the error bound. The same subdivision argument, refined uniformly over this interpolation, gives the identity's value one, a contradiction. Any such zero lies within $r_0/2$ of the center by the error bound.

It follows that a gap of norm at most $r$ occurs on area at least $c r^2/P_B^2$ of the two variables, for $`0<r`$ sufficiently small, by the Lipschitz bound. Conditional on the previously revealed data, integrating over all the prescribed disks and other list variables gives probability at least

```math
                         e^{-C_1 k\log k} r^2
```

in each retained qualifying block, absorbing polynomial factors. Take $r=\exp(-C_2 k\log k)$ with $10 C_2>C_1+1 $. By the conditional success bound, except with probability exponentially small in $N$, at least $N e^{-C_1 k\log k}r^2/(2P_B)$ disjoint pairs have such a gap (increase $P_B$ if needed). To return to the full map use (7) with tolerance $r$ in place of one. The exceptional fraction is at most

```math
          P_B e^{-c H^7}+r^{-1} P_B e^{-c'R}
                          < e^{-C_1 k\log k}r^2/(4P_B)
```

for sufficiently large $B$, again outside an exponentially unlikely event. Hence at least half the pairs stay within $3r$. By (2), $`U\ge (a_*/2)W-CN`$, giving

```math
                 U/N\ \ge\ c e^{-C_1 k\log k} r^{-10}/P_B-C.
```

The right side can exceed any preassigned $M$ by fixing $B$ large enough. This proves (14).

### 6.3 A separate fixed-size diagnostic

For any fixed $N$, suppose a $C^1$ diffeomorphism of the full position torus takes an input with one coincident pair to an output with **no** coincidence. Then $E_Q w^2=\infty$. Indeed near that input the hot density is at most $C e^{-c/r^{12}}$ by the lower bound on the remaining pair energies. The cold output density and absolute Jacobian are bounded below by positive constants there. Changing variables in $\int p^2/q$ gives an integral bounded below by a positive multiple of $`\int_0^{r_0} r e^{c/r^{12}}dr=\infty`$ in relative polar coordinates. If the relevant $f_i$ is bounded away from zero in this output neighborhood then $V_i$ is infinite too. At least one of the two has this property on a sufficiently small neighborhood for continuous potentials there since their zeros are disjoint. The statement concerns the extension to a collision, even though collisions themselves have probability zero. Conversely a finite empirical weight fraction cannot certify the absence of this problem. Neither collision diagnostic has been checked on the benchmark's fitted parameter values.


### 6.4 An exactly invertible example at 43, 172, 344 and beyond

For a concrete class 2 example take the ternary composition and temperatures of §1. Leave species 2 and 3 fixed. Each species 3 center $j$ computes

```math
 b_j=\prod_{l\ne j:\,\mathrm{type}(l)=3} h(r_{jl}),
```

where $h$ is zero through 2, one from $9/4$ on, and $3t^2-2t^3$ between, with $t=4(r-2)$. Each species 1 particle at $x$ moves to

```math
                x+\sum_{j:\,\mathrm{type}(j)=3} b_j g(x-x_j),
       \qquad g(z)=\tfrac18 z(1-|z|^2)_+^2 .
```

This is a two-stage, training-free local flow. Centers with nonzero $b_j$ have disjoint open unit disks. Inside each disk the two derivative eigenvalues of $g$ are $(1-s)^2/8$ and $(1-s)(1-5s)/8$ with $s=|z|^2$. The latter polynomial before division by eight has minimum $-4/5$ at $s=3/5$ and maximum 1. Thus for fixed centers the displacement is $1/8$-Lipschitz, including periodically. Each particle map is invertible by contraction of $x\mapsto y-\mathrm{displacement}(x)$ on the torus. Its derivative is nonsingular. The full map is a $C^1$ diffeomorphism by the triangular dependence and the inverse function theorem. Its determinant is the product of the two shifted eigenvalues $1+b_j\lambda$ for each affected particle over the moving labels. This is an example for analysis, with no attempt to optimize cooling.

In a centered box of side $6\sqrt{N/43}$ put a species 1 and a species 2 particle at the origin, with one species 3 center at $(-1/2,0)$. Put all other species 3 particles at $(2,j/(4N))$ for consecutive $j$ starting at 1. Put the remaining species 1 and 2 particles at $(j/(4N),-3/2)$ and $(j/(4N),3/2)$ respectively, starting again at 1 for each. The one active center has $b=1$ and moves the first particle to $(9/256,0)$, leaving all other positions unchanged. The image has no coincidences. The two extra species 2 particles with the smallest $j$ can be brought arbitrarily close to one another while remaining distinct and stationary, so the image energy can be made arbitrarily large. By (2) and boundedness away from collisions this gives a neighborhood on which both $|f_i|$ are bounded below, even without relying on exact matching at the potential cutoff. Thus §6.3 and (10),(13) imply the following **exact population results**, including for these three sizes.

| $N$ | species counts | $\eta$ | $`V_1,V_2`$ | $`\tau_1,\tau_2`$ for independence Metropolis |
|---:|---:|---:|---:|---:|
| 43 | 20, 11, 12 | 0 | both infinite | both infinite |
| 172 | 80, 44, 48 | 0 | both infinite | both infinite |
| 344 | 160, 88, 96 | 0 | both infinite | both infinite |

There is also a direct proof of (14) for this example. In §6.1 use an isolated list at $(0,0),(9/256,0),(-1/2,0)$ in species order with an empty buffer of width 4. Use sufficiently large **fixed** blocks and a single color at a time. Place the first and third particles in sufficiently small fixed disks there, require the second particle to lie within $r$ of the first particle's **output**, and put all remaining labels in the outer grid disks as in §6.2. The inputs stay uniformly separated for small $r$, and the exterior cannot influence this interaction. The success probability is at least $c r^2$ by the same conditional volume and energy argument. No flag selection or truncation is needed. Thus except with probability $e^{-c_r N}$ there are at least $c' r^2 N$ disjoint output pairs within $r$, giving $U/N\ge c''r^{-10}-C$. Take $r$ sufficiently small. These exact failures for one explicit flow illustrate the difference between a finite observed weight fraction and its population limit.


## 7. Source comparison and limits of the result

* [Jung, Biroli and Berthier (2024), Fig. 7, Fig. 8, §V B and Fig. 14](https://doi.org/10.1088/2632-2153/ad6ca0) report a small-system relaxation-time advantage near $T=0.2$, poorer performance at 172 and an argument suggesting exponential deterioration. Equations (1)–(10) derive an exponential rate from the interaction and proposal restrictions, without postulating an extensive mismatch. Section 4 covers a fixed number of explicit force stages under stated envelopes. Neither the envelopes uniformly in $N$ nor the collision condition are inferred from plots. A small *observed* displacement is insufficient for a deterministic cap.
* There is a limited numerical comparison available by arithmetic alone. From [§§III A,D, IV D,E and App. A](https://arxiv.org/abs/2404.09914v2), at 43 particles near the quoted $T_{\rm NF}=0.2$, $`100<R_{\rm eff}<1000`$ out of $200000$ gives an empirical fraction between $1/2000$ and $1/200$. Their nominal prior budget is $200000\cdot10^4$ MD time units. At step $0.005$ this corresponds to $4\cdot10^{11}$ MD steps, or between $4\cdot10^8$ and $4\cdot10^9$ steps per empirical effective sample before other costs. The two training passes imply $(512+4\cdot4096)/64=264$ mini-batch updates under full batching. Those updates, data preparation and evaluation are not priced by the prior step count. The source uses an energy relaxation threshold for its speed comparison. These quantities do not give two matched RMS-error timings. There is no extrapolation of this fraction to larger $N$.
* [Schebek, Noé and Rogal, §§3–4](https://arxiv.org/abs/2509.25486v2) demonstrate transfer of local augmented generators to larger crystalline systems. Their base laws and physical setting differ from a hot canonical liquid. Linear cost of a forward pass by itself leaves the overlap question open. [Leoni et al., §XI C](https://doi.org/10.1063/5.0341332) discuss the size limitation and possible combinations with local sampling. Here the Metropolis result concerns independent global draws. [Grenioux et al.](https://arxiv.org/abs/2512.16607v4) also analyze numerical likelihood errors in continuous flows for amorphous systems. The overlap bounds here persist even granting exact likelihoods.
* The table in §6.4 is specific to a constructed flow. Reproduction of the trained 43/172 runs remains outstanding. No target trajectories, independent equilibrium reference, fitted weights, training times or 344-particle MD timings were generated. The finite-size, end-to-end speedup question in PC-6114 remains open. An experiment would need independent fits and hot configurations, an equilibrium reference such as independently validated swap runs, normalization and numerical reversibility checks, and replicated errors for both observables at equal target precision with all setup charged. The results here exclude an asymptotic strategy under explicit hypotheses and identify failures that an empirical ESS alone can miss.

## 8. Reproduction and verification scope

From the deliverable directory run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -S verify_all.py > verification_output.txt
~~~

The standalone verifier uses integer and rational arithmetic, raises explicitly on failure and rejects optimized mode. It checks the printed model constants, the strict coefficient comparison in (6), source budget arithmetic, finite packing and binomial inequalities, and the exact two directions of collision in §6.4 at all three sizes. It checks (9)'s event Cauchy inequalities and (11),(13) on finite laws by enumeration and an independent linear solve for the Metropolis Poisson equation. For the latter the matrix is $I-K_M+{\bf1}P^\top$ on column functions, so its inverse on centered inputs sums the centered transition powers. All finite test laws are positive, hence a positive refreshment probability ensures convergence as in §5.4. It also enumerates every path of lengths one through six for a four-state chain to test the finite-budget mean, variance and lag bounds. Negative controls interchange the temperatures, disable the displacement and invert the Metropolis ratio. The captured standard output accompanies the verifier. Finite tests do not establish the continuum or limiting arguments, which are given analytically above.

