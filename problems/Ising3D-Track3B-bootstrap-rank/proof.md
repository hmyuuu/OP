# Roadmap Target

**Collection** · [3D Ising](https://openrsi.foundation/openrsi-physics/ising-3d/)  
**Track and block** · Track 3B — Properties assumed by the bootstrap  
**Problem ID** · The collection identifies this row by title and assigns no separate PC number.  
**Status** · Partial result for expert review

## Roadmap checklist

- [x] **Framework and every input.** Use random currents for the zero-field, unit-coupling nearest-neighbor ferromagnet on $\mathbb Z^3$ with spins $\pm1$, free infinite-volume limit, and fixed local observables. Define $\beta_c$ by the onset of plus magnetization. The proof derives the finite graph identities and uses [critical continuity](https://doi.org/10.1007/s00220-014-2093-y), [current mixing](https://arxiv.org/abs/2406.15243v2) and, only for block variances, [bubble divergence](https://arxiv.org/abs/2404.05700). The finite tests alone use $\exp(\beta)=2$ for exact rational weights.
- [x] **A priori controllable error estimate.** Before any comparison, equations (4), (6) and (10) of the proof bound the errors from spatial separation, finite neighborhoods and mixing. Taking the separation to infinity, then the radii $s,R,h$ to infinity in that order, gives absolute errors $o(g(x))$ for odd probes and $o(g(x)^2)$ for even probes, where $g$ is the critical spin correlation. The mixing theorem gives no numerical rate.
- [x] **Non-MC and non-bootstrap compliance.** No Monte Carlo or bootstrap numbers, fitted parameters or numerical critical coupling enter the argument or the checks.
- [x] **Benchmark comparison and remaining open gap.** This analytic result makes no numerical prediction, so there is no numerical benchmark comparison. The rank bounds apply at two specified scales. The energy covariance could decay faster than $g(x)^2$. Proving continuum unitarity and exactly one relevant scalar of each parity remains open.

---

# Rank bounds for local observables at the critical point of the three-dimensional Ising model

Huai-Ming Yu and Qingyun Qian

## 1. Statement and scope

The question is whether a second scalar with the same parity can contribute independently at long distances. The result below fixes two normalizations directly on the lattice. At either normalization a single reference observable suffices for every fixed local probe of the corresponding parity. At a finer normalization more fields may become visible.

Take the nearest-neighbour Ising model on the simple cubic lattice, with weight proportional to
$`\exp(\beta\sum_{\langle u,v\rangle}\sigma_u\sigma_v)`$, spins $\pm1$, no field, and $\beta=\beta_c$ defined by onset of plus magnetization. Use the infinite-volume free limit. Write $`\Lambda_r(a)=\{z:|z-a|_\infty\le r\}`$, $`\Lambda_r=\Lambda_r(0)`$, $`g(x)=\langle\sigma_0\sigma_x\rangle`$, $`\sigma_A=\prod_{a\in A}\sigma_a`$, and $\tau_x$ for translation by $x$. All supports and coefficients of local functions are fixed as $|x|_\infty\to\infty$. We work with real functions. Cubic invariance of the observables is allowed but unnecessary.

**Theorem.** There are cubic-invariant linear functionals $u$ on odd local functions and $v$ on even local functions, with $u(\sigma_0)=1$ and $v(1)=0$, such that

```math
\begin{aligned}
\langle F\,\tau_x H\rangle/g(x)&=u(F)u(H)+o(1) &&\text{for odd }F,H,\\
\mathrm{Cov}(F,\tau_x H)/g(x)^2&=\tfrac12 q(x)v(F)v(H)+o(1)
&&\text{for even }F,H.
\end{aligned} \tag{1}
```

Here $0\le q(x)\le1$ can be chosen **simultaneously for all fixed local functions**. The errors tend to zero in every direction, uniformly for bounded coefficients in a fixed finite basis. The assertion includes no positive lower bound on $q$ or $v$. Neither an exponent nor a scaling limit is assumed.

In particular, the odd matrix at scale $g$ converges to a matrix of rank one if the spin is included. For a common list of probes at the two ends, every accumulation matrix in the even sector at scale $g^2$ lies on one positive semidefinite ray, possibly reduced to zero. For fixed even $`F_1,F_2,H_1,H_2`$, this gives

```math
\det[\mathrm{Cov}(F_i,\tau_x H_j)]_{i,j=1}^2=o(g(x)^4).
```

A stronger form uses the bond energy $`e=\sigma_0\sigma_{\hat e_1}`$. There is a linear $w$ with $w(e)=1$ such that

```math
 \mathrm{Cov}(F,\tau_x H)=w(F)w(H)\mathrm{Cov}(e,\tau_x e)+o(g(x)^2)
 \quad\text{for even }F,H. \tag{1a}
```

Thus if the nearest-neighbour energy is negligible on this scale, every fixed even local observable is negligible there. The error remains absolute on this scale.

Formula (1) also permits different left and right bases. An exact lattice subtraction is $F-u(F)\sigma_0$ for odd $F$. Its correlation with every fixed odd probe is $o(g)$. If $v(K)\ne0$, subtracting $v(F)K/v(K)$ has the analogous effect at scale $g^2$ for even functions.

**Relation to the open row.** Two independent fields with a nonsingular matrix of leading two-point coefficients cannot both be realized by fixed local probes at the corresponding normalization. For instance, if $g\sim c |x|^{-2\Delta}$, these tests concern dimensions $\Delta$ and $2\Delta$. They leave room for faster decays, including relevant scalars of dimension below three. The leading nonconstant even normalization could be much smaller than $g^2$. Section 9 describes further limitations.

**Inputs and error convention.** The inputs are the model above, finite graph identities proved below, critical continuity [1] and Panis's current mixing theorem [2]. We give error bounds before taking limits, in particular (6) and (10) below. They are qualitative in the mixing scale. No fit, extrapolation, numerical critical coupling, Monte Carlo value, bootstrap datum or comparison is used. There is no numerical prediction here.

## 2. Finite graph identities and a uniform arm bound

Work first in a finite free box. Edges can be deleted. Write $`Z_D^S=\sum_{\partial n=S}\prod_{e\in D}\beta^{n_e}/n_e!`$ for currents on edge set $D$ with odd-degree set $S$, and $`Z_D=Z_D^\varnothing`$. The ratio $`Z_D^S/Z_D`$ is $`\langle\sigma_S\rangle_D`$, by Taylor expansion. Repeated sources cancel by symmetric difference $\triangle$. A pair of currents is weighted by the product of its weights, divided by $Z_D^2$ unless explicitly turned into a probability by conditioning on both source sets. All connectivity is by positive edges of their sum. Singletons count as components.

For a fixed sum of the two currents, distinguish the copies of each edge. Colorings by the two currents have equal weight. Reversing colors along a path between connected vertices $a,b$ toggles $`\{a,b\}`$ in both sources, preserving any condition on the sum. More generally one can toggle a set meeting each component evenly by pairing its vertices within components. This proves switching, including the identity

```math
 P_D^{\varnothing,\varnothing}(a\leftrightarrow b)=\langle\sigma_a\sigma_b\rangle_D^2 .
```

The same argument gives the second Griffiths inequality, since imposing an extra feasibility event only decreases a nonnegative sum. In particular correlations are increasing in nonnegative couplings by differentiation.

Let $m(r)$ be the center magnetization in the radius $r$ cube with its inner vertex boundary fixed plus, using the maximum norm. For **any** finite subgraph of the lattice, including one with holes,

```math
 P_D^{\varnothing,\varnothing}(a\leftrightarrow \partial\Lambda_r(a))\le m(r)^2. \tag{2}
```

To see this, for each possible cluster vertex set $C$ of $a$ strictly inside the cube, the probability is its connected internal weight times $`Z_{D\setminus C}^2/Z_D^2`$, where all edges incident to $C$ are deleted. Add couplings between boundary vertices only, adjoining isolated missing boundary sites first. The internal weight is unchanged. The logarithmic derivative of the ratio is twice the difference of a deleted-graph and a full-graph spin correlation, hence nonpositive. Wiring the boundary by taking these couplings to infinity can therefore only increase the hitting probability. In the wired limit the hitting event has probability equal to the square of the correlation with one boundary spin by switching. Indeed a spanning tree of added edges has positive counts with probability tending to one, since a count conditioned to be even is zero with probability $1/\cosh J$. With that spin fixed plus, the outside factors out and missing interior couplings can only decrease the magnetization. This proves (2). Critical continuity [1] gives $m(r)\downarrow0$.

Put $t=\tanh\beta_c\in(0,1)$. The parity graph $`p_e=n_e\bmod2`$ has weight $t^{|p|}$ up to a common factor. Independently attach a bit of probability $1-1/\cosh\beta_c$ to each edge. An edge is occupied if its parity is odd or its bit is set. This gives the exact support law conditional on parity. To transfer a sum with sources $S\triangle\partial T$ to one with sources $S$, replace $p$ by $p\triangle T$, reuse the independent bits and multiply by

```math
 W_T(p)=t^{|T|-2|p\cap T|}\le t^{-|T|}. \tag{3}
```

The support must be read **after** this change. For two currents use independent bits and multiply weights.

For fixed even source sets the toggles can be taken in a common fixed box along an exhaustion, so (2) and (3) also justify passing any connectivity test among finitely many marks to infinite volume. A discrepancy with a large finite restriction requires a path from a mark or an endpoint of a toggled edge to large distance in the original sourceless pair. For this passage only, $x$ is fixed. Cylinder convergence follows from the usual free current limit [2], or by expanding the finite collection of specified edge weights and using spin moment convergence. Connectivity of exterior marks after deleting edges is covered by the same bound.

## 3. Local changes at two distant ends

Fix a deterministic choice of finite parity graph $T(U)$ for each even set $U$ with $\partial T(U)=U$, for example a union modulo two of coordinate paths joining paired sites. Take $T(\varnothing)=\varnothing$. At the right end translate the construction by $x$.

Use [2, Theorem 2.5, (2.8) and (2.9)] at criticality. For one or two independent currents each with sources $0,x$, the law on a fixed neighborhood of zero has a direction-independent limit as $|x|\to\infty$, denoted respectively by $\mu$ or $\mu^{\otimes2}$. Indeed (2.9) makes all such cylinder probabilities Cauchy. We include independent support bits when needed. The same holds at the other end after translation, with distant source $-x$. For bounded local variables $L,H$ in radius $h$ at either end, and any indicator $E$ on edges outside both radius $R$ cubes, (2.8) at each end gives

```math
 \left|\mathbb E[LH E]-\mathbb E[L]\mathbb E[H]P(E)\right|
 \le 8\|L\|_\infty\|H\|_\infty\,\alpha(h,R) . \tag{4}
```

Here $\alpha$ is the supremum event covariance for one inner and one exterior event as in (2.8), over distant sources outside radius $R$, taking the larger value for one and two currents. Take $`|x|_\infty>2R+2h+2`$. Independent bits may be integrated out. The bound follows by layer integration for signed functions and two applications of mixing. For fixed $h$, $\alpha(h,R)\to0$. It suffices to approximate exterior tests by cylinder events. No relative mixing estimate for rare events is invoked.

For odd $A,B$, make the changes $`T(A\triangle\{0\})`$ and $`x+T(B\triangle\{0\})`$ in a single $0,x$ current. Division by $g(x)$ exactly normalizes the sum. Formula (4) with $E=1$ proves the first line of (1), with

```math
 u(\sigma_A)=\mathbb E_\mu W_{T(A\triangle\{0\})}.
```

In particular this is positive. Independence of paths and cubic invariance follow by taking the remote probe to be a single spin. For the even functional one can always make the local path rule cubic invariant by averaging over the finite cubic group, independently at each end. We adopt this averaging in the definitions below.

## 4. An exact expansion for even covariance

Let $A,B$ be nonempty even sets, writing $B_x=x+B$. In a current pair with total sources $A\cup B_x$, call a component odd if its intersection with $A$ is odd. It then also meets $B_x$ oddly. Write $k$ for their number, necessarily even. Switching all of $A$ shows that the covariance is the weight of $`k>0`$ for sources $(A\cup B_x,\varnothing)$. On that event sum over all odd components $C$, and within each choose $`i\in A\cap C,\ j_x=x+j\in B_x\cap C`$, with weight

```math
 [k\,|A\cap C|\,|B_x\cap C|]^{-1}.
```

These weights sum to one. Switch $i,j_x$ between the two currents. For the resulting sources

```math
 S_1=(A\setminus\{i\})\cup(B_x\setminus\{j_x\}),\qquad S_2=\{i,j_x\},
```

the second current connects the marked pair. Let $D_{ij}$ be zero if their component is not odd, and the displayed weight otherwise.

Take as reference two independent currents each with sources $0,x$, with probability law $P_x$. At the left end use parity changes

```math
 T_1=T((A\setminus\{i\})\triangle\{0\}),\qquad
 T_2=T(\{i\}\triangle\{0\}),
```

with product weight $`W_{A,i}=W_{T_1}(p_1)W_{T_2}(p_2)`$, and use the corresponding translated changes on the right. Thus

```math
 \frac{\mathrm{Cov}(\sigma_A,\sigma_{B_x})}{g(x)^2}
 =\sum_{i\in A,j\in B}\mathbb E_{P_x}
 \big[ W_{A,i} W_{B,j}^{x}\,D_{ij}(\text{changed pair})\big]. \tag{5}
```

The choices of the paths can be averaged outside this identity. Constant observables give zero separately. The rest of the proof separates the endpoints of the nonlocal test $D_{ij}$.

## 5. Resolving the connections outside two holes

Fix $R$ large enough that all local changes and marks are strictly inside the radius $R$ cubes at $0,x$. Remove edges with **both** endpoints in either closed cube. The remaining exterior graph has ports on the two shells of radius $R$, called left and right. Ignore isolated interior vertices. A port carries the two bits of the two exterior degrees modulo two, computed using only exterior edges. The sum modulo two of the left labels is $11$, and likewise on the right, since each current has an odd number of sources in either cube. Each exterior component has a type, the sum of its left labels. The right sum equals that type by parity. The exterior and its labels are unchanged by our toggles.

Write $E_R$ for the event that the only nonzero types are one $10$ and one $01$, counted with multiplicity. The following estimate is for the reference pair. A patch on one side means the corresponding cube of radius $`s>R+2`$ with only the exterior edges retained. Assume $`|x|_\infty>2s+2`$.

**Exterior estimate.** Except on an event of probability at most

```math
 C_R\,[g(x)^2+m(s-R-1)^2], \tag{6}
```

one of the following holds.

1. There is just one nonzero component type, $11$.
2. $E_R$ holds. For every exterior component its ports on each side are connected to one another within the patch on that side.

The constant is finite for each fixed $R$. In particular, the estimate permits $s$ much larger than $R$. We prove it in a finite free box containing both patches, with the box correlation $g_{\rm box}(x)$ in place of $g(x)$, and then pass to the limit. For clarity, the arguments below give bounds on unnormalized source sums divided only by the appropriate sourceless partition functions.

**Uniform source bounds.** On the exterior graph $D$, fix any source subset of ports odd on each side. Its normalized weight is at most $`K_R g_{\rm box}(x)`$. Enlarge to the full box by Griffiths monotonicity and toggle paths in each cube converting the source to the center, as in (3). This applies to any further deletion of edges as well. One can take $K_R=t^{-2M}$ where $M$ is the number of edges inside one radius $R$ cube. It also bounds any single port-to-opposite-port correlation divided by $g_{\rm box}(x)$. After fixing the interior currents one sums exterior weights for exactly these kinds of sources. The total price for summing over the interiors is bounded independently of $x$ by $\exp(4M\beta_c)$, since $`Z_D\le Z_{\rm box}`$ and all interior constraints can be dropped in that upper bound.

**Counting excess through components.** In one parity graph trace a trail starting at a chosen remaining source. Test untested incident edges in a fixed order, discarding zeros and traversing ones until another remaining source is first reached. Mark the two sources paired and iterate. Before termination parity guarantees continuation, including at a return to the starting vertex. Take the least remaining source in a fixed ordering. A prescribed subset may be placed first in this order.

Here are the weight details. Put $`H_D=\sum_{\partial p=\varnothing} t^{|p|}`$ on the edge set $D$. For a prescribed history of completed trails with tested edges $J$ and $l$ occupied tested edges the prefix factor is $`t^l H_{D\setminus J}/H_D`$, multiplied by the spin moment for the unpaired sources on $D\setminus J$. This follows by summing the untested parities. For the first trail from $a$ to $b$, summing its prefix factors gives at most $`\langle\sigma_a\sigma_b\rangle_D`$. Indeed with just $a,b$ as sources the same histories are allowed and have no remaining sources. Inducting with Griffiths monotonicity bounds any specified pairing by the product of its two-point functions. This derivation concerns parity graphs only, with support bits integrated out.

Every exterior component odd in a color must have at least one through trail of that color. Three or more components odd in the same color therefore cost at most $`C_R g_{\rm box}(x)^3`$ for that current and $`K_R g_{\rm box}(x)`$ for the other. The number of components odd in each color is itself odd. Once these excess events are removed the types are exactly as in cases 1 or 2. Division by $g_{\rm box}(x)^2$ gives the first error in (6).

**Why same-side ports in case 2 connect locally.** Fix a component $C$ with two left ports $a,b$ connected globally in the exterior but disconnected in the left patch. Choose a color in which $C$ has even left source count. This is possible for types $00,10,01$. It also has even right count in that color. In the left patch the class of $a$ either has odd count of that color or acquires odd count after switching $a,b$ between the currents on the exterior. The union is preserved and the count on $C$ is still even. This switch need not preserve the prescribed exterior sources. It gives a bound by the sum of two source weights, both still odd on each side in each color. We may split by the vertex partition of the ports and the choice of $a,b$ and color. The number of choices is bounded in terms of $R$ alone.

It suffices, then, to bound a case in which the left patch class has odd count. Let $U$ consist of **all** selected-color sources in $C$ on both sides. Start the single-color exploration with these sources before any others, always choosing an unpaired member of $U$. In the event being bounded they pair internally since no occupied edge goes from $C$ to its complement. Some trail must leave its own radius $s$ patch. Otherwise every left patch class would pair internally. For the upper bound retain just these two conditions on the prefix, dropping the other restrictions on the union.

Sum these prefix factors. They are bounded by the normalized single-current weight with source set $U$ of a parity path from a port out of its patch. To verify this, run the same deterministic exploration with sources $U$ alone. Each retained history stops at the same sources, with all tested zeros and ones unchanged, and the untested normalized moment at completion is one. The corresponding histories are disjoint. The omitted sources in the original exploration were avoided by the retained trails up to each stop. In the original graph their remaining normalized moment is at most $`K_R g_{\rm box}(x)`$ by oddness on each side. The other current costs at most another $`K_R g_{\rm box}(x)`$.

To bound the $U$-only weight we must toggle inside the exterior graph itself. The even sets of ports on each side can be paired along the radius $R$ shell **using exterior edges** by stepping out to the shell $R+1$, joining there, and returning. Equivalently choose paths from each port to that connected shell and pair on a spanning tree there. Denote the resulting mod-two edge set by $T$. Its size is bounded by a constant $L_R$ and it lies in the two radius $R+1$ patches. Apply (3) in $D$ itself. A path leaving its patch now implies a sourceless connection from some vertex of a radius $R+1$ cube to distance at least $s-R-1$, by taking the part after the last visit to that cube before exit. Add a second independent sourceless current and apply (2). The weight is at most

```math
 t^{-L_R}\,2(2R+3)^3 m(s-R-1)^2 .
```

This proves the second error in (6) after division and finite unions. The right side is identical. The proof never requires a pair of residual currents on different graphs to obey (2).

For an explicit overestimate of $C_R$, let $N=2(2R+1)^3$, $L_R=12(2R+3)^3$, $J=2(2R+3)^3$. One may use

```math
 e^{4M\beta_c}\big[2 N! K_R^4 + 16 N^2 N^N K_R^2 t^{-L_R}J\big].
```

The first term counts pairings in either color. The second allows all port partitions, ordered pairs, sides, colors and both source choices. This bound is intended for the stated order of limits only.

**Extra estimate for a zero-type crossing.** A component of type $00$ meeting both sides could link the two nonzero components through identifications on alternating sides. We exclude all such crossings by the following bound.

Fix a left port $a$ in such a component. For each possible vertex set $C$ of its full exterior component, remove $C$. On the complement each color still has sources odd on both sides, so replacing their two partition functions by sourceless ones costs at most $`K_R^2 g_{\rm box}(x)^2`$. The edge weights inside $C$, and the constraint that it is exactly the component of $a$, are unchanged. Fix the two source subsets $`U_1,U_2`$ inside $C$ by summing over at most $4^N$ possibilities. The resulting sum over $C$, now with **no** outside sources, is bounded by the pair weight with sources $`U_1,U_2`$ of a connection from the left to the right shell. Both subsets are even on each side. Toggle both on their own radius $R+1$ shells as above. Before leaving the left radius $s$ cube the connection must traverse the unchanged annulus, so (2) bounds this weight by $t^{-2L_R}J m(s-R-1)^2$. This proof uses only a decomposition by the actual cluster of a fixed vertex, so the sum of the bounded terms introduces no factor counting possible shapes. With the interior weights restored, the additional constant is at most

```math
 C'_R=e^{4M\beta_c} N4^N K_R^2 t^{-2L_R}J.
```

## 6. From the exterior estimate to a product

For radius $s$ containing the left marks and changes, compute the component of $i$ in the changed pair restricted to the full left radius $s$ cube. Let $a_s$ count its members of $A$ and define

```math
 f_{A,i,s}=\frac{\mathbf 1_{\{a_s\ {\rm odd}\}}}{a_s},\qquad
 L_{A,i,s}=W_{A,i} f_{A,i,s}. \tag{7}
```

Use the analogous right variables. There is no zero denominator. On the good event of (6) with zero-type crossings also excluded,

```math
 D_{ij}=\tfrac12 \mathbf 1_{E_R} f_{A,i,s} f^x_{B,j,s}. \tag{8}
```

To check this identity, contract each exterior component to a vertex. Its left type records the flux of each color into the left cube modulo two. If there is only a single $11$, every full component has even total left source count, since the sum of its two flux bits is zero modulo two. In case 2 each left-side group obtained by joining exterior components through the left interior has its exact port relation visible in the left patch. Indeed every exterior relation among left ports is already realized there. Include any interior vertices and components without ports in this grouping. For each group the sum of its left types equals the pair of parities of its interior sources, by summing degrees in the interior. In particular the group containing $i$ must contain the $01$ component, since $i$ is the only left source in color two. Its number of $A$-marks is odd precisely when it does not also contain the $10$ component. The same statements hold on the right.

Then the only links between the left and right groupings in case 2 are the two nonzero components. If they merge on either side, all global counts are even. Otherwise exactly two global components have odd counts, and the marked component has precisely the left and right counts in (7). This finishes the check of (8).

## 7. Taking the limits without a hidden relative error

Under $\mu^{\otimes2}$, perform the left changes alone and define

```math
 v(\sigma_A)=\sum_{i\in A}\mathbb E_{\mu^{\otimes2}} L_{A,i,\infty},\qquad
 L_{A,i,\infty}=\lim_{s\to\infty}L_{A,i,s}. \tag{9}
```

The increasing sets of connected marks stabilize almost surely, since $A$ is finite. The sequence of parity indicators itself need not be monotone. Set $v(1)=0$. The weights are bounded by a constant depending only on the fixed paths. Extend both functionals by the spin monomial basis.

We spell out the scale separation. Fix a pair of indices and paths. Let $B_0\ge1$ bound both endpoint weights, let $`h<R-1<s-3`$ include the marks and changes in the radius $h$ patches, and write $`\ell_h,r_h`$ for the two limiting local expectations in (7) at radius $h$. Let $\delta_x(h)$ be the sum of the absolute discrepancies of their two finite-separation expectations from these limits. Let $b_x(h,s)$ be the sum of the probabilities at the two ends that the changed connected mark set differs between radii $h$ and $s$, under $P_x$. With $`Q_R(x)=P_x(E_R)`$ and $`|x|_\infty>2s+2R+2`$, (4)–(8) give

```math
\begin{split}
 \left|\mathbb E_{P_x}[W_{A,i} W_{B,j}^x D_{ij}]
       -\tfrac12 Q_R(x)\ell_h r_h\right|
 \le B_0^2\big[ &(C_R+C'_R)(g(x)^2+m(s-R-1)^2)\\
 &+b_x(h,s)+4\alpha(h,R-1)+\delta_x(h)\big].
\end{split} \tag{10}
```

The exterior edges at the ports lie outside radius $R-1$, explaining the offset in (10). In particular one must reduce the endpoint test back to $h$ before invoking mixing. The criterion at $s$ overlaps the exterior.

For fixed $h,R,s$, let $|x|_\infty\to\infty$. The term $g(x)$ tends to zero, for example by the squared connectivity identity, (2) and [1]. Also $\delta_x(h)\to0$, and $b_x(h,s)$ tends to its local limiting counterpart, bounded by the sum $b_\infty(h,\infty)$ for differences between $h$ and infinity. This last bound tends to zero as $h\to\infty$. Now let $s\to\infty$ at fixed $R,h$, then $R\to\infty$, then $h\to\infty$. Bounded convergence, finite summation and (5) give

```math
 \lim_{R\to\infty}\limsup_{|x|_\infty\to\infty}
 \left|\frac{\mathrm{Cov}(\sigma_A,\sigma_{B_x})}{g(x)^2}
       -\tfrac12 Q_R(x)v(\sigma_A)v(\sigma_B)\right|=0 .
```

Choose radii $R_n\uparrow\infty$ making the limsup below $1/n$ for the first $n$ monomial pairs of a fixed enumeration. Choose increasing separation thresholds above $4R_n+4$ where the corresponding errors are below $2/n$. Between successive thresholds take $`q(x)=Q_{R_n}(x)`$, and set it to zero below the first. This proves (1) simultaneously. In particular there is no need to assume independence between two long paths conditioned to avoid one another or convergence of their avoidance probability.

## 8. A nearest-neighbour energy detects every surviving even contribution

First $u(\sigma_a)=1$ for each $a$, by taking $F=H=\sigma_a$ in (1) and using positivity. Consequently $g(x-a)/g(x)\to1$. Under the one-end limit $\mu$, changing the source from zero to $a$ by (3), including the weight, gives the translated probability law $\mu_a$ of a current from $a$ to infinity. Indeed this holds on every cylinder by changing the finite-separation law first, with normalizing factor $g(x-a)/g(x)$. Thus for distinct $a,b$,

```math
 v(\sigma_a\sigma_b)=2(\mu_a\otimes\mu_b)(a\not\leftrightarrow b)
```

by (7) and (9). In particular all nearest-neighbour products have the same $v$, independent of location and direction. If $`v(e)>0`$, (1a) follows with $w=v/v(e)$.

Suppose $v(e)=0$. We show that all even covariances are $o(g^2)$. Otherwise by expansion into monomials and nonnegativity there exist nonempty even $A,B$, a sequence of separations going to infinity and $`d>0`$ such that their covariance is at least $d g(x)^2$. Use (5) and fix $R$ containing both local templates strictly in their respective interiors. By (6) and the zero-type crossing bound, choose a **fixed** $s$ sufficiently large that the total discarded contribution after normalization is below $d/2$ for large separations in this sequence. This uses bounded weights and finitely many summands. By a subsequence and $D_{ij}\le1$, some $i,j$ therefore have switched pair weight at least $c g(x)^2$ on good configurations with $`D_{ij}>0`$, for $`c>0`$. Here the pair sources are $`S_1,S_2`$ of Section 4, and weights have denominator $Z^2$. This last assertion can equally be used in sufficiently large finite boxes at each separation, reducing $c$ by a factor two, by the fixed-separation passage of Section 2.

On these configurations the two nonzero exterior components stay separate after gluing. Call their full components $`C_1,C_2`$ in order $10,01$. In each radius $s$ patch, the groups of interior vertices of the radius $R$ cube are exactly the global connectivity classes restricted to these vertices. This follows from the local port property, absence of any third crossing and absence of a merger on the other side. In the left groups, color one has an odd number of sources in the $C_1$ group only. Color two has just $i$, in the $C_2$ group. The right has the same description with $j_x$.

Perform the following bounded changes on each side.

1. Pair the color-one sources within their groups along occupied **union** paths in the patch, leaving one source $a$ in $C_1$. Toggle color one on those paths. This uses the parity of each group and needs no new union edge.
2. Follow any nearest-neighbour path in the radius $R$ cube from $a$ to $i$. Let $b'$ be the first vertex belonging to $C_2$ and $a'$ its predecessor. Toggle color one on the initial segment through $a'$, moving its remaining source there. This may add edges but none touches $C_2$.
3. Move $i$ to $b'$ by toggling color two on a local union path in $C_2$. Such a path exists by the group property. Use the analogous construction on the right.

For these changes we work directly with the three states of an edge in one current, of weights $`1,\sinh\beta_c,\cosh\beta_c-1`$ for zero, odd and positive even. When toggling, keep every occupied edge occupied by exchanging odd and positive even, and send zero to odd. The resulting two currents have one source of each color on each side, at adjacent vertices. The two colors' marked pairs are still disconnected in the union because no new union edge touched $C_2$. All changes were on a bounded set of edges. Choosing paths deterministically gives a bounded-loss weight comparison. If $l$ edge-color entries were available, every output has at most $3^l$ preimages and the weight ratio is at least the smallest divided by the largest of the three edge weights, raised to $l$.

There are only finitely many possible ordered local bond choices. By (5) before transfer to reference currents, each output weight contributes with factor $1/2$ to a nearest-neighbour bond covariance. Thus the sum over the fixed finite list of bond pairs of these covariances is at least a positive constant times $g(x)^2$ along the sequence, also after the box limit. This contradicts (1) and $v(e)=0$. In this case any linear $w$ with $w(e)=1$ works, for example the monomial coefficient of $e$. This proves (1a).

## 9. What the lattice theorem does and does not establish

The simplest even example is $`A=\{a,b\}`$. Each term of (9) tests whether the two marked sites remain disconnected after changing the two sources separately. If all these amplitudes vanish then the entire even matrix on this scale tends to zero. Dividing by a vanishing disconnection probability would require additional estimates. The odd result also has a direct large-block implication. For any fixed odd $F$, real bounded Riemann-integrable test function $\varphi$ supported in the unit cube, and $D=F-u(F)\sigma_0$,

```math
 \frac{\mathrm{Var}(\sum_{a\in\Lambda_n}\varphi(a/n)\tau_a D)}
      {\sum_{a,b\in\Lambda_n} g(b-a)}\longrightarrow0 .
```

Indeed the far pairs cost at most an arbitrary $`\epsilon\|\varphi\|_\infty^2`$ times the denominator by (1). The finitely many offsets left over cost $`O_\epsilon(|\Lambda_n|)`$. The denominator divided by volume diverges by [3, Theorem 1.8] and $g\ge g^2$, using an inner half cube. The same proof with $g^2$ gives vanishing normalized variance for every even $D$ with $v(D)=0$, and by (1a) also for $D=F-w(F)e$ for every fixed even $F$, using precisely the three-dimensional bubble divergence in [3]. The bubble result is needed only for these block corollaries. Thus after division by the square root of the respective denominator, the centered differences tend to zero in $L^2$ even for overlapping blocks.

This is partial progress on multiplicities. The estimates have no power saving up to a scaling dimension of three. They give no exclusion of extra scalars at intermediate scales, no completeness of fixed-support probes in a continuum theory, and no construction of that theory or proof of its full unitarity. In particular, if the energy covariance is $o(g^2)$, the rank bound at $g^2$ does not constrain multiplicity at the energy scale. The evidence consists of the analytic argument and independent finite identity tests. The tests cannot establish an infinite-volume theorem on their own.

## Sources

1. M. Aizenman, H. Duminil-Copin and V. Sidoravicius, [Random Currents and Continuity of Ising Model's Spontaneous Magnetization](https://doi.org/10.1007/s00220-014-2093-y), also [arXiv:1311.1937](https://arxiv.org/abs/1311.1937).
2. R. Panis, [The incipient infinite cluster of the FK-Ising model in dimensions d ≥ 3 and the susceptibility of the high-dimensional Ising model](https://doi.org/10.1007/s00440-025-01452-y), [arXiv:2406.15243v2](https://arxiv.org/abs/2406.15243v2), Theorem 2.5. The three-dimensional extension matters. The earlier [Aizenman–Duminil-Copin mixing theorem](https://doi.org/10.4007/annals.2021.194.1.3) alone would not suffice here.
3. H. Duminil-Copin and R. Panis, [New lower bounds for the (near) critical Ising and φ⁴ models' two-point functions](https://arxiv.org/abs/2404.05700), Theorem 1.8.

