# A strict extension of the planar rigidity bound for the cubic Ising model

Partial result for [Physics Commons PC-646](https://openrsi.foundation/openrsi-physics/#commons/p/PC-646), [3D Ising collection, roughening transition](https://openrsi.foundation/openrsi-physics/ising-3d/).

## 1. Statement

Use spins $\pm1$, zero field, and weight $`\exp(\beta\sum_{uv}\sigma_u\sigma_v)`$ on the simple cubic lattice, with each unordered nearest-neighbour bond counted once. Fix plus exterior spins at heights $z\ge0$ and minus exterior spins at $`z<0`$. Put

```math
 r_0=\frac{3011}{1250},\qquad R=\frac{1207111}{500000},
 \qquad \beta_0=\tfrac12\log r_0,\qquad K_*=\tfrac12\log R .
```

**Theorem.** For every $\beta\ge\beta_0$, every integer $n\ge2$ and every $x\in[-n,n]^2\cap\mathbb Z^2$, the Gibbs law in $[-n,n]^2\times[-n,n-1]$ with the above exterior satisfies

```math
 \langle\sigma_{(x,0)}\rangle
 =-\langle\sigma_{(x,-1)}\rangle
 \ \ge\ \frac{99}{100}\left[1-
       \left(\frac{2}{R-R^{-1}}\right)^4\right]^{1/8}
 \ >\ \frac14.                                                    \tag{1}
```

Consequently every subsequential local limit for these boxes breaks vertical translation symmetry. In particular, **if the transition in PC-646 exists, then**

```math
 \beta_R\le \beta_0 <0.4395643491 < \beta_c(2)=\tfrac12\log(1+\sqrt2).
```

The first inequality also follows directly from the existence conclusion without asserting monotonicity of the family of Dobrushin states. If $`\beta_R>\beta_0`$, choose a temperature parameter strictly between $`\max(\beta_0,\beta_c(3))`$ and $\beta_R$, contradicting (1).

The question of a nonempty interval above $\beta_c(3)$ with **all** Gibbs states translation invariant remains open here, as does existence of a separating threshold. The bound concerns Gibbs-state symmetry breaking. It makes no classification of pure states or claim about the distribution of interface heights.

### Context and inputs

The comparison of [van Beijeren (1975)](https://doi.org/10.1007/BF01614092) proves translation breaking for $`\beta>\beta_c(2)`$. See also [Friedli and Velenik, §3.10](https://doi.org/10.1017/9781316882603.004), [Aizenman, Appendix F](https://arxiv.org/abs/2509.02850) and the reflection method and higher-dimensional result of [Jiang and Lang, §§1, 3](https://arxiv.org/abs/2611.27805). Our additional step keeps some three-bond paths outside the middle plane and proves a strictly stronger two-dimensional bond comparison conditional on *all* the other observed bonds.

The external exact planar inputs are the square-lattice critical point (also [Beffara and Duminil-Copin, Theorem 1](https://arxiv.org/abs/1006.5073) at $q=2$) and the Onsager–Yang spontaneous magnetization formula, given in [Baxter, (2.1)–(2.2)](https://arxiv.org/abs/1103.3347). The latter is needed only to give an explicit size to the positive gap. The finite inequalities use the additional rational parameter $\rho=167/200$, 128 closed intervals, and the integers of the local cubic geometry. These choices were made by testing sufficient inequalities. No numerical estimate of the 3D transition, simulation, bootstrap datum or fitted physical parameter enters the argument. This is a one-sided theorem with exact arithmetic. It is not a point prediction for the transition.

## 2. Fold through the central plane

First work in a symmetric box $B\times[-m,m]$ with $B=[-n,n]^2\cap\mathbb Z^2$, $m\ge1$, with the same exterior. Denote the central spins by $s_x$. At a positive height pair the upper spin with the lower spin at its mirror. Give the pair label $A$ if they agree and $D$ if they disagree. Retain the upper spin as its sign. Thus an $A$ pair is $(a,a)$, a $D$ pair is $(d,-d)$, and an exterior reflected pair is $D$ with sign $+$.

The exact weights follow by adding the two reflected bond energies.

* The midplane has coupling $\beta$ and plus exterior.
* Two adjacent pairs of the same label interact with coupling $2\beta$. Different labels have factor 1.
* The two bonds from $s_x$ to heights $\pm1$ give coupling $2\beta$ to the sign of the first pair if it is $A$, and factor 1 if it is $D$. Call the former bond the spoke.

Let $r=e^{2\beta}$, $u=r^2-1$, and $b=r-r^{-1}=u/r$. Leave the $D$ spins in spin variables. On the graph of central sites and $A$ sites use the Fortuin–Kasteleyn expansion with one ghost vertex for the central plus exterior. Keep separate edges to the ghost for separate exterior neighbours. Apart from constants common to every label pattern, each central edge contributes $1+(r-1){\bf1}_{s=t}$. For every present doubled bond the factor is exactly

```math
 e^{2\beta st}=r^{-1}(1+u{\bf1}_{s=t}).
```

Its closed weight is $r^{-1}$, and its open weight is $b{\bf1}_{s=t}$. In particular the prefactor must be retained when the labels change. Absent doubled bonds have factor 1. One sums over all label patterns, without placing any independent probability law on them.

Each open bond imposes equality. Conditional on the graph and open edges, the remaining component signs are independent and fair except for the positive ghost component. Thus $\langle s_x\rangle$ is the probability of connection to the ghost. In sums involving only equalities one may also give the ghost an independent fair sign, by the common flip symmetry of this graph. The $D$ signs are separate and their boundary stays fixed.

## 3. Observe a planar graph

For each internal planar edge $e=xy$, let $a,c$ be the pairs above $x,y$ at height one. The detour $P_e$ is present when both labels are $A$ and all three bonds $x a, a c, c y$ are open. Give each internal edge a separate independent Bernoulli mark of probability $\rho$. Observe $J_e=1$ if the direct planar edge is open **or** the detour is present and marked. On ghost edges observe the direct edge alone. These auxiliary coins are summed exactly.

Every observed connection is an actual connection. We will show for $r_0\le r\le R$ that $J$ dominates the planar FK law with $q=2$, interior coupling $`K_*`$ and original exterior bond coupling $\beta$. An FK edge with parameter $t=e^{2K}$ has conditional open-to-closed odds $t-1$ if its endpoints are already connected off that edge and $(t-1)/2$ otherwise, by the component count. This prescription is increasing in the rest of the graph.

It suffices to lower-bound the conditional odds of $J_e$ given $J_{\ne e}$ by that prescription at the same observed rest. Indeed the two single-edge heat-bath chains can then be updated at the same random edge using the same uniform variable in ordered configurations. All patterns have positive weight (one can take all pairs $D$), so both finite chains converge to their laws. This proof requires no association property of the projected law.

For ghost edges the needed comparison follows immediately by summing the direct open/closed weights. If a connection is visible in the rest, it exists in the full graph with the edge deleted. Otherwise opening the edge costs at worst a factor $1/2$ in component signs.

For an internal edge, delete the direct edge, condition on $J_{\ne e}$ and sum without imposing a mark constraint on $e$. Write $p$ for the conditional probability of $P_e$ in this deleted-edge law and $q$ for that of a full connection between $x,y$ there. Then $q\ge p$. Reinserting the edge gives the exact observed odds

```math
 \frac{(r-1)(1+q)/2+\rho p}{1-\rho p}.                            \tag{2}
```

Indeed, the direct open term includes every mark outcome, and the direct closed term contributes to $J_e=1$ only through a marked detour. No other observed variable uses the deleted direct edge.

The point of thinning is that a closed observed edge only *discounts* an open detour. Requiring every detour to be displayed could make several adjacent spokes very expensive to activate.

## 4. A local lower bound for the detour

We prove that for a computable $`\delta>0`$,

```math
 p\ge\begin{cases}
 \delta&\text{if }x,y\text{ are connected in }J_{\ne e},\\
 \delta/2&\text{otherwise}.
 \end{cases}                                                     \tag{3}
```

In the deleted-edge sum, fix the labels and $D$ signs outside $a,c$, and all FK edges except those incident to $a,c$. Retain only compatible choices. Do not fix the component signs of the exterior FK graph. Sum the marks subject to the given observed edges. All factors depending only on the exterior can be suppressed. We prove (3) uniformly for each such choice, which allows summation over it.

### 4.1. One side of the edge

Consider $a$ with its spoke to $x$, postponing $ac$. Apart from $c$ it has three horizontal neighbours and one upward neighbour among the pairs, counting any boundary pins. Of these four let $k$ be $A$ and let $`z\in\{0,1\}`$ indicate whether the upward neighbour is $A$. Thus $z\le k\le z+3$. Multiply **every** option at this side by $r^k$ to cancel the closed factors along edges to $A$ neighbours when $a$ is $A$.

An incident observed edge with open direct bond imposes no restriction. For a closed direct bond and open remote spoke, a closed observation gives an open horizontal bond a factor $1-\rho$ when the local spoke is open. An open observation with a closed direct edge forces the local label $A$, its spoke open and the corresponding horizontal bond open and marked. If the remote spoke is absent or closed, the observation is determined by the direct edge. The upward bond is never constrained by the observations.

Write $`D_a,C_a,O_a`$ for the resulting local weights for a $D$ pair, an $A$ pair with closed spoke, and an $A$ pair with open spoke, respectively, summing the local sign. These are functions of the exterior component colours. On a forced side $`D_a=C_a=0`$, and $O_a$ is a nonnegative linear combination of products of equality indicators. This last property holds for all three weights in every case. In the unforced case, with $t_i$ the colours of the $k$ agreement neighbours,

```math
\begin{aligned}
 D_a&\le r^4+r^{2k-4},\\
 C_a&=r^{-1}\sum_{s=\pm1}\prod_{i=1}^k (1+u{\bf1}_{s=t_i}),\\
 O_a&=b\prod_{i=1}^k(1+\lambda_i u{\bf1}_{s_x=t_i}).
\end{aligned}                                                     \tag{4}
```

Here $\lambda_i$ is 1 or $1-\rho$ horizontally and 1 upward. For the first bound the $4-k$ exterior disagreement signs contribute $r^k(r^j+r^{-j})$, where $|j|\le4-k$. For a forced open horizontal bond its factor in $O_a$ would instead be $`\rho u{\bf1}_{s_x=t_i}`$. Several forced bonds are allowed.

### 4.2. Comparisons under additional equalities

Write $E$ for expectation over independent fair exterior component signs. Let $F$ be any nonnegative linear combination of products of equalities among these signs. There are numbers $`d_{kz},c_{kz}`$ such that

```math
 E[F D_a]\le d_{kz}E[F O_a],\qquad E[F C_a]\le c_{kz}E[F O_a].     \tag{5}
```

For forced sides take both constants zero. For the other sides it suffices to impose the equalities in any one monomial of $F$. The merged components still have independent fair colours. Let $\pi$ be their induced partition of the $k$ neighbour indices. For each block $T$ put $m_T=|T|$, and let $h_T$ count upward indices in the block. With $v=1+(1-\rho)u$, define

```math
\begin{aligned}
 C_\pi&=\frac{2}{r}\prod_{T\in\pi}\frac{1+r^{2m_T}}2,\\
 O_\pi&=b\prod_{T\in\pi}\frac{1+r^{2h_T}v^{m_T-h_T}}2,\\
 d_{kz}&=\max_\pi\frac{r^4+r^{2k-4}}{O_\pi},\qquad
 c_{kz}=\max_\pi\frac{C_\pi}{O_\pi}.
\end{aligned}                                                     \tag{6}
```

The conditional average of $C_a$ is $C_\pi$, by summing a free local sign against fair block colours. For $O_a$, condition first on $s_x$ and use the smaller horizontal factor. An independent block matches $s_x$ with probability $1/2$. A block already identified with $x$ matches certainly, which only increases the average. This proves (5), including the empty partition. The extra equalities are essential because the neighbourhoods need not be independent.


### 4.3. Joining both sides

Let the side types $i,j$ range over the eight pairs $(k,z)$ and the forced type. Put $`a_i=1+c_i`$ and

```math
 M=\max_{i,j}\{r(d_i d_j+a_i a_j)+d_i a_j+a_i d_j\},
 \qquad \delta=\frac bM.                                         \tag{7}
```

Let $`S=E[O_a O_c]`$. Given compatible exterior data this is positive, as is seen by setting all component colours equal. With $ac$ restored, the total weight $Z$ in this local calculation satisfies

```math
\begin{aligned}
 Z\le E[ &rD_aD_c+r(C_a+O_a)(C_c+O_c)\\
         &+D_a(C_c+O_c)+(C_a+O_a)D_c]\le M S .
\end{aligned}
```

The first inequality uses that the restored bond weight after summing its FK status is at most $r$ between like labels, and 1 otherwise. This holds before summing either local sign. The second inequality applies (5) to one side at a time with the opposite factor as $F$. In particular, replacing a closed-spoke contribution by an open one preserves the permitted class of multipliers.

The weight for $P_e$ is exactly

```math
 b E[O_a O_c\,{\bf1}_{s_x=s_y}].
```

In each equality monomial of $`O_a O_c`$, the additional equality costs at most a factor 2, so this is at least $b S/2$. If a path between $x,y$ is observed off $e$, equality holds with certainty in every contributing term. Indeed each edge of the path either uses a fixed direct open edge, a completely exterior open detour, or a detour forced by a missing direct edge. In the last case its equality indicators are present even before restoring $ac$. No other detour uses $ac$. This gives weight $bS$ and proves (3) after normalization and averaging. The factors $r^k$ on each side cancel from this ratio.

### 4.4. Conditional odds and interval arithmetic

For an observed connection $q=1$ in (2). In the other case $q\ge p$. Applying (3), the sufficient inequalities for domination at the interior parameter $R$ are

```math
 R_{\rm con}=\frac{r}{1-\rho\delta}\ge R,\qquad
 R_{\rm sep}=\frac{r+(r-1+\rho)\delta/2}{1-\rho\delta/2}\ge R.        \tag{8}
```

These are respectively 1 plus the lower bound on the connected odds, and 1 plus twice the lower bound on the separated odds.

The attached exact calculation proves (8) throughout $[r_0,R]$. Here are the details needed to replicate the certificate. Split into 128 equal closed cells $[l,h]$. In $O_\pi$ take $r=l$. In $C_\pi$ use $2/l$ and $h^{2m_T}$. Bound the first numerator in (6) by $h^4+\max(l^{2k-4},h^{2k-4})$. All denominators are positive. Use the resulting upper constants and $h$ for the prefactor $r$ in (7), testing all 81 ordered pairs. Call the maximum $\overline M$. Use $\underline\delta=(l-1/l)/\overline M$ and $r=l$ in (8). The expressions increase in both variables in this range. The true $\delta$ lies in $(0,1)$ since the forced pair alone contributes $`r>b`$ to $M$.

| Quantity across the 128 cells | Minimum certified lower bound, displayed downward |
| --- | ---: |
| $\underline\delta$ | 0.002664228818 |
| $R_{\rm con}$ | 2.414223994655 |
| $R_{\rm sep}$ | 2.414530968547 |

The program uses each cell's own $\underline\delta$ together with its own $l$. Combining unrelated minima would discard needed information. There are 21 distinct block-size and upward-incidence patterns across the eight unforced types. The checker generates them from all labelled partitions of at most four neighbours. These finite comparisons are the computer-assisted part of the proof.

## 5. Positive magnetization and the infinite-volume statement

By §§3–4 the mean spin in the plane is at least the probability of a planar connection to the ghost under the comparison law. This equals the planar plus-boundary Ising mean with interior coupling $`K_*`$ and exterior edge coupling $\beta$. Write $f_x(t)$ for the finite planar mean with exterior coupling $`tK_*`$ and unchanged interior. By the GHS inequality, $f_x$ is concave for $t\ge0$. Since $f_x(0)=0$, for $r_0\le r\le R$,

```math
 \langle s_x\rangle \ \ge\ f_x(\beta/K_*)
 \ \ge\ \frac{\beta_0}{K_*}f_x(1)
 \ \ge\ \frac{\beta_0}{K_*}\,m_2^+(K_*).                       \tag{9}
```

The last comparison follows by conditioning a larger planar plus box outside the smaller one. For $r\ge R$ it suffices to use direct edges alone. Their law dominates the planar FK law at the same $\beta$ by the argument of §3 with no marks, so the last bound still holds. All finite-volume comparisons include sites next to lateral boundaries.

For completeness, the GHS step used here is decrease of spin covariances under increasing nonnegative fields, applied to the derivative of $f_x$ in the boundary fields. See [Ding, Song and Sun, Remark 1.2](https://arxiv.org/abs/2107.09243). A short derivation follows. For two independent copies of a ferromagnet with fields $H\ge0$, let $U$ be their disagreement sites. Conditional on $U$, the first spins on $U,U^c$ are independent systems with doubled internal couplings and respective fields $0,2H$. Thus the covariance of two spin products is nonnegative. In the half-expectation of the product of the two copy differences, each difference is zero or twice the corresponding first-copy product. Spin-product means are nonnegative by power-series expansion. This proves the Griffiths monotonicity used below.

The weight of $U$ is proportional to $`Z_U(2K,0)Z_{U^c}(2K,2H)`$ on induced graphs. Each partition function is log-supermodular in the set of sites. To see this, add a free site and integrate the log partition change from turning on its field and incident bonds. Increasing the old set increases the common integrands by Griffiths and adds nonnegative ones. Complementation preserves log-supermodularity, hence the law of $U$ is positively associated by the finite FKG inequality. The two-spin covariance is the mean of the increasing function $`2{\bf1}_{x,y\in U}\langle\sigma_x\sigma_y\rangle_{U,2K,0}`$. The derivative in $H_z$ of the log weight is the decreasing function $`2{\bf1}_{z\in U^c}\langle\sigma_z\rangle_{U^c,2K,2H}`$. Their covariance is nonpositive, as needed.

For the square lattice $`R>1+\sqrt2`$, and

```math
 m_2^+(K_*)^8=1-\sinh(2K_*)^{-4}
             =1-\big(2/(R-R^{-1})\big)^4 .
```

The checker compares eighth powers and shows $`\beta_0/K_*>99/100`$. For the log evaluations it uses $t=(x-1)/(x+1)$ and

```math
 0<\log x-2\sum_{j=0}^{17}\frac{t^{2j+1}}{2j+1}
 \le \frac{2t^{37}}{37(1-t^2)}\qquad (x>1).
```

In particular $`0.4395643490<\beta_0<0.4395643491`$. The exact comparison $`r_0<1+\sqrt2<R`$ certifies strict extension of the planar range independently of decimal rounding. For the displayed comparison with $0.4395643491$, one may also use $`2.41<1+\sqrt2`$ and the same series at $x=2.41$.

Finally take the asymmetric box of (1). Condition on its bottom layer at $z=-n$. Replacing it by all minus can only decrease the magnetization above, by ferromagnetic spin ordering. The remaining box is the symmetric one with $m=n-1$, so (9) applies. The original asymmetric law is invariant under $z\mapsto-1-z$ followed by a spin flip. This gives the opposite bound in the adjacent layer. This step rules out a translation-invariant limit with a positive mean everywhere. Compactness supplies subsequential limits, and the finite-range conditional probabilities pass to the limit on cylinder functions, giving the Gibbs property. The two local means retain opposite signs and separation greater than $1/2$. This proves (1).

## 6. Verification scope

The executable checks (6)–(8) and the scalar comparisons with integers and rational numbers. It also independently averages side colours at $r_0$, including cases where the central site shares a component with a neighbour. In a $2\times2\times3$ symmetric box it checks every original spin weight against its folded representation and computes the full observed graph law by conditioning on spins and spokes. Two parallel ghost bonds at each corner are combined by taking their union, with parameter $r^2$. All 1,024 single-edge conditional comparisons on that eight-edge graph are tested. These small examples are diagnostics. The uniform proof uses the local inequalities and conditional comparison.

The negative controls remove thinning, lower the trial endpoint without changing the bound, substitute a subcritical reference, and impose an excessive target on the exact small box. A failed sufficient inequality under changed parameters is not evidence that the physical statement at those parameters is false. The local certificate does not check the full conjecture in Lean. The general mathematical deductions require review.

