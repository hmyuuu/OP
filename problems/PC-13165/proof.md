# How far can a boundary-connected Ising interface protrude?

Partial result for [Physics Commons PC-13165](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13165) in the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/).

## 1. Result and scope

Consider a curved patch as in the question. Look along **one fixed normal**, orient it from plus to minus, and take the last crossing towards the minus side after filling droplets. At sufficiently low fixed positive temperature, under the hypotheses below, the signed displacement $`H_L`$ in lattice units satisfies

```math
  H_L/L\longrightarrow 0 \quad\text{in every finite positive moment},
  \qquad 0<c_\beta\le {\rm Var}(H_L)=o(L^2)
```

for all sufficiently large $L$ in the variance bound. For every sufficiently small **fixed** $`\epsilon>0`$ the probability of at least one genuine crossing at signed distance at least $\epsilon L$ is

```math
                     \exp[-\Theta_\epsilon(L)] .                 \tag{1}
```

In fact the lower bound extends to every fixed fraction within the probing segment for the graph profiles specified below. There is a uniform exponential **lower** tail bound about the median even at intermediate distances. The upper bound at intermediate distances involves explicit local spin-count events, see (8). In particular it would be incorrect to infer a bounded width by treating the upper constant in (1) as uniform down to microscopic distances.

This controls the speed of a large excursion. It leaves open the order of a typical one-point fluctuation. A separate consequence for the **maximum over a patch** is a logarithmic lower bound with high probability.

### Inputs

* The lattice is $`\Lambda_L=\{0,\ldots,L\}^3`$, with unit nearest-neighbor coupling, zero field, and Gibbs weight $`\exp(\beta\sum_{\langle x,y\rangle}\sigma_x\sigma_y)`$ on unordered internal bonds. All inner boundary sites are pinned. Here $\beta$ includes the coupling and inverse thermal energy. Take $\beta\ge6$ finite and assume the hypotheses of Cerf and Pisztora [CP, §1.2] for $q=2$, $d=3$, $p=1-e^{-2\beta}$, namely $p$ above their slab threshold and equality of free and wired FK infinite-cluster densities. Their inverse temperature is $2\beta$ since their Hamiltonian counts disagreements. These FK conditions hold sufficiently near $p=1$ [CP, p. 650]. The constant 6 is a convenient sufficient threshold for the elementary bounds here.
* On the boundary of the unit cube prescribe relatively open plus and minus patches separated by a piecewise smooth seam. Use [CP]'s discretization with plus first. A site on the rescaled boundary within distance strictly less than $1/L$ of the plus patch gets plus, and the rest get minus. The closures cover the boundary. For definiteness one may use plus below and minus above a graph with values strictly between 0 and 1, including plus on the bottom and minus on top for large $L$.
* As in the question, assume the continuum partition minimizing [CP]'s anisotropic surface functional **including its boundary mismatch cost** is unique up to null sets and has a smooth curved bulk patch. Use a small compact subpatch with a two-sided $C^2$ tubular neighborhood, the two open sides belonging a.e. to the corresponding phases. Fix $x$ on it, unit normal $\nu$ towards minus, and a sufficiently small $`a>0`$ so that $x+s\nu$, $|s|\le a$, lies inside that neighborhood away from the box boundary. Constants may depend on these fixed data. Section 8 gives a conditional construction of graph profiles and identifies its extra hypothesis on surface tension. We do not prove that regularity for the Ising tension.
* No fitted coefficients, numerical critical data, Monte Carlo or bootstrap inputs enter. There is no extrapolation or numerical prediction. All estimates below are inequalities. The finite enumeration accompanying this note has zero arithmetic truncation error for the cases it tests and plays no role in inferring thermodynamic limits.

### Which interface?

All connectivity below is by nearest-neighbor bonds. Let $`C_+`$ be the union of raw plus components touching the pinned boundary. In $`\Lambda_L\setminus C_+`$ let $M$ be the union of components meeting the boundary. Label the remaining vertices $P$. The separator consists of the dual plaquettes of $P$ – $M$ bonds. This fixes a convention even with overhangs or regions connected to a pin by a narrow neck.

Every $M$ vertex can reach a minus pin within $M$. Every $P$ vertex can reach a plus pin within $P$, since each filled hole abuts $`C_+`$. On a crossing bond the $P$ endpoint belongs to $`C_+`$ (a hole cannot touch $M$), and the $M$ endpoint is raw minus (a raw plus neighbor would join $`C_+`$). Thus every separator bond really disagrees. A raw spin differing from its label belongs to a raw component disjoint from the boundary, since any minus path to a minus pin lies in $M$. Adding plus spins enlarges $`C_+`$ and can only shrink $M$. The filling discards isolated islands and does not require a single-valued height field.

Round $Lx+s\nu$, $`-aL<s<aL`$, coordinatewise to the nearest lattice point. Keep constant coordinates at ties fixed, take one-sided limits at the ends, and split simultaneous jumps in coordinate order. This gives a simple path $`v_0,\ldots,v_N`$ within distance 2 of the line. Let $`d_i`$ be the jump time on the outgoing bond of $`v_i`$, with $`d_N=aL`$. Set

```math
 H_L=\max\big(\{-aL\}\cup\{d_i:v_i\in P\}\big).
```

If the initial label is $P$ and final label $M$, this is the last $P$ – $M$ crossing. The two endpoint conventions cost at most $C e^{-cL}$ in probability by §5. A jump time differs from the corresponding bond midpoint's normal projection by a bounded lattice error. We use jump times throughout, so tied digital steps cause no rounding ambiguity.

## 2. Two elementary surface bounds

Write $`b(S)=|\partial_e S|`$ for the full edge boundary in $\mathbb Z^3$ of a nonempty finite vertex set, and $n=|S|$. For coordinate projections of sizes $`A_1,A_2,A_3`$,

```math
  b(S)\ge2\sum_i A_i\ge6n^{2/3}.                               \tag{2}
```

Indeed each occupied coordinate line contributes at least two ends. For the projection inequality, bound $n$ by the sum of $f(x,y)g(x,z)h(y,z)$ over triples, using the three projection indicators. Cauchy–Schwarz in $z$ bounds the inner sum of $gh$ by $`\|g(x,\cdot)\|_2\|h(y,\cdot)\|_2`$. Another Cauchy–Schwarz in $(x,y)$ gives $`n\le\sqrt{A_1A_2A_3}`$.

For any specified $y$, the number of $S\ni y$ with $S$ and $\mathbb Z^3\setminus S$ connected and $b(S)=b$ is at most

```math
                            b\,144^b .                           \tag{3}
```

To see connectivity of the dual cut, partition its plaquettes by shared-edge adjacency. All cut edges around one primal unit square have duals sharing one dual edge, so each component separately has even incidence around each square. Every closed nearest-neighbor walk reduces by commuting perpendicular steps across squares and cancelling backtracks. Thus crossing parity for each component is path independent between given endpoints. A nonempty component by itself therefore defines a cut. Connectedness on both sides makes the original cut minimal, since any remaining crossing joins the two sides. There can be only one component.

The first exit along the positive first-coordinate ray from $y$ has at most $b$ possible positions. Each occupied layer perpendicular to the ray contributes at least four transverse boundary edges. Starting at the exit plaquette, a depth-first traversal of a spanning tree takes $2(b-1)$ steps with at most 12 choices per step. Its visited set recovers the cut and hence its finite side. This proves (3) including the anchoring factor. The layer argument also shows $b\ge4(t+1)$ if a connected set containing $y$ reaches $\ell^\infty$ distance $t$.

For convenience write

```math
 T_k(z)=\sum_{b\ge k} b z^b
       ={z^k[k-(k-1)z]\over(1-z)^2},\qquad
 \eta=10^{-5},\quad z_1=144e^{-\beta},\quad z_2=144e^{-2\beta+1/2}.
```

Here $`z_1<1/2`$ and $`27T_6(z_2)<\eta/4`$, using $`e>8/3`$ and $`\sqrt e<2`$. The verifier checks rational upper bounds for these constants.

## 3. A local test for an excursion, at every scale

Let $`B_R(y)`$ be an integer sup-norm cube, $R\ge2$, contained in the free interior. Choose either label $\ell$ and identify it with its sign. Let $`N_\ell(V)`$ count **raw** spins of this sign in $V$. For arbitrary fully pinned boundary spins,

```math
 \Pr\!\left(y\text{ has label }\ell,\ 
          N_\ell(B_R(y))\le \tfrac12\eta R^3\right)
 \le T_{2R}(z_1)+\exp(-\eta R^2/4).                            \tag{4}
```

The right side can always be capped by one. Neither the variational hypothesis nor a macroscopic limit enters this estimate.

### 3.1. Growth or a cut with many disagreements

On the label event, let $`S_t`$ be the component of $y$ of that label restricted to $`B_t(y)`$. It reaches the outer layer since it has a path to a pin. Its complement in $\mathbb Z^3$ is connected. In fact any vertex of the opposite label has its own path out of the cube, and a vertex of the same label outside $`S_t`$ cannot meet $`S_t`$ before leaving the cube on its label path. The exterior of the cube is connected.

For $`\lceil R/2\rceil\le t<R`$, write $`b=b(S_t)`$ and let $m$ count cut edges going to the **same label**. These necessarily leave $`B_t`$. The other $b-m$ cut edges are raw disagreements, including those that leave the cube towards the opposite label.

If $m\le b/4$, at least $3b/4$ cut edges disagree. For a fixed candidate set, flipping all spins inside preserves the pins and increases log weight by at least $2\beta(2\cdot3b/4-b)=\beta b$. The flip is injective, so the probability of this many disagreements on that cut is at most $e^{-\beta b}$. By (3) and $b\ge4(t+1)\ge2R$, the probability of **any** such cut is at most $`T_{2R}(z_1)`$. There is no sum over histories or radii needed.

Otherwise the same-label exits supply at least $m/6$ distinct new vertices of $`S_{t+1}`$. By (2),

```math
 |S_{t+1}|>|S_t|+\tfrac14|S_t|^{2/3}.
```

For $u\ge1$, $`(u+1/14)^3-u^3\le u^2[(1+1/14)^3-1]<u^2/4`$. Thus

```math
 |S_R|\ge(\lfloor R/2\rfloor/14)^3\ge (R/42)^3>\eta R^3 .
```

Counting every outward edge as a new same-label neighbor would invalidate this argument.

### 3.2. Filled volume versus raw volume

For one fixed raw sign take the components of that sign disjoint from the pins. For each component $A$ let its hull be $A$ together with all finite components of $\mathbb Z^3\setminus A$. Hulls are connected, have connected complement and are contained in the free interior, since every pin can reach infinity outside $A$. Every interior endpoint of a hull boundary bond lies in $A$. Each such bond disagrees.

Hulls of this sign are nested or disjoint. For distinct components $A,B$, connectivity puts $B$ either in a hole of $A$ or outside its hull. In the first case the exterior of the hull of $A$ is connected to infinity avoiding $B$, giving hull inclusion. In the second case, if also $A$ is outside the hull of $B$, the connected hull of $A$ avoids $B$ and meets its infinite exterior, giving disjointness. Distinct maximal hulls cannot be adjacent, since the facing endpoints would be raw spins in adjacent components of the same sign.

Consequently for any prescribed family of simultaneously present maximal hulls, the probability of their joint occurrence is at most $`\exp(-2\beta\sum_S b(S))`$. Flip their union, using disjoint cuts and injectivity for that fixed family. Incompatible families have probability zero. This avoids counting configurations of holes inside a prescribed hull.

Let $`V=B_R(y)`$, $w(S)=|S\cap V|$ and $W$ the sum of $w$ over the present maximal hulls of the chosen sign. By (2),

```math
 w\le\min\{(b/6)^{3/2},27R^3\},\qquad w/R\le b/2,
```

where the second inequality uses $w^{2/3}\le b/6$ and $w^{1/3}\le3R$. Expand the product of $`1+(e^{w/R}-1)\mathbf1_{\{S\ {\rm present}\}}`$ over candidate maximal hulls. The joint bound and $\log(1+x)\le x$ give

```math
 \log {\mathbb E}e^{W/R}
 \le \sum_S e^{-2\beta b(S)}(e^{w(S)/R}-1)
 \le {|V|\over R}\,T_6(z_2).
```

Indeed $e^u-1\le ue^u$ and summing $w(S)$ at fixed $b$ counts the possible hulls once per anchor in $V$, bounded by (3). Hence

```math
 \Pr(W\ge\eta R^3/2)\le\exp(-\eta R^2/4).                       \tag{5}
```

Use this for the raw sign **opposite** to $\ell$. A filled $\ell$ site of that raw sign lies in one of its maximal hulls. If §3.1 produced more than $\eta R^3$ sites and the raw count in (4) is small, (5) applies. This proves (4).

The same one-hull flip in a box with all plus pins bounds the probability of a minus spin at a given site by $`T_6(144e^{-2\beta})`$. In the plus state the minority density $\rho=(1-\theta)/2$ therefore satisfies

```math
                       27\rho<\eta/4.                            \tag{6}
```

Here $\theta$ is the wired FK infinite-cluster density. The identity follows by the wired coloring coupling [CP, §2.2], since a cluster attached to the plus pins has fixed color and an unattached cluster is fair. Equivalently, pass to wired boxes using the connection probability to their boundary. For any fixed inner box its boundary-connection event bounds the larger-box connection from above, while domination of the infinite wired restriction by finite wired conditions gives the reverse limiting bound.

## 4. From the empirical phase theorem to local counts

Use [CP, §1.2, Theorems 1.1 and 1.3] with $f=\lceil\log^2(L+2)\rceil$, so $f/\log L\to\infty$ and $L/f^2\to\infty$. Let $`r_j(z)`$ be the count of color $j$ in the half-open cube of side $f/L$ about $z$ in rescaled coordinates, divided by $f^3$. Write $`A_*^j`$ for the two deterministic minimizing phases. Define

```math
 X_L=\sum_{j=\pm}\int_{A_*^j}|r_{-j}(z)-\rho|\,dz .
```

For every **fixed** $`\delta>0`$ there is $`c_\delta>0`$ such that, for sufficiently large $L$,

```math
                       \Pr(X_L>\delta)\le e^{-c_\delta L^2}.       \tag{7}
```

Indeed the empirical partition comprises local strict majorities and a tie class. Theorem 1.3 gives a good rate function in the sum of symmetric-difference volumes. Its infimum off any open ball about the unique minimizer is positive after subtracting the minimum, by compactness of sublevels. The rate controls the measure of sites in the wrong empirical phase or tied. Where the phase is correct, the required density error is one of the integrated errors in Theorem 1.1, superexponentially small in probability at speed $L^2$ for any fixed positive tolerance. Elsewhere the error is bounded by one. This proves (7).

Suppose $R\ge f$ and the continuum cube centered at $y/L$ of sup radius $(R+f/2)/L$ is entirely in the deterministic phase $j$ up to a null set and interior to the domain. Integrate $`r_{-j}`$ over that cube. Each raw spin of sign $-j$ in $`B_R(y)`$ contributes its full kernel mass $L^{-3}$. The cube has volume at most $27(R/L)^3$, so

```math
            N_{-j}(B_R(y))\le27\rho R^3+L^3 X_L .
```

By (6), on $`X_L\le(\eta/4)(R/L)^3`$ this count is at most $\eta R^3/2$. All such inequalities hold simultaneously. This explains the need for (4). The empirical theorem alone allows filaments of vanishing relative volume.

## 5. A bound along one normal

Shrink the tube so the distance to the deterministic surface along it is the absolute normal coordinate, and the tube stays at least $2a$ from the box boundary. For indices with $`|d_i|\ge h`$, put $`R_i=\lfloor|d_i|/16\rfloor`$ and let $`\ell_i`$ be the wrong sign, plus at positive times and minus at negative times. Define

```math
 Q_L(h)=\bigcup_{i:\,|d_i|\ge h}
     \{N_{\ell_i}(B_{R_i}(v_i))>\eta R_i^3/2\}.
```

There are constants $`C,c>0`$ independent of $h,L$ such that, for $64\le h\le aL$,

```math
 \Pr(|H_L|\ge h)
 \le \Pr(Q_L(h/2))+Ce^{-ch}
 \le \Pr\big(X_L>(\eta/4)(h/(64L))^3\big)+Ce^{-ch}
       \quad\text{if } h\ge64f .                                \tag{8}
```

The first inequality needs no $f$ restriction. For positive height there is a wrong $P$ site with $`d_i\ge h`$. For negative height at most $-h$, choose a jump strictly between $-h$ and $-h/2$. Such a jump exists since some coordinate has speed at least $1/\sqrt3$. Its outgoing vertex must be $M$. In either case use (4) for the wrong labels. There are at most a constant number of jumps per unit interval and $`R_i\ge |d_i|/32`$ here. Summing the two tails in (4) thus costs $Ce^{-ch}$ without a factor growing with $L$. If $h\ge64f$ all these radii are at least $f$. The enlarged cubes in §4 stay on the correct side since $`2+\sqrt3(R_i+f/2)<|d_i|`$. This gives the second inequality.

With $h=\epsilon L$ fixed as a fraction of the side, (7) now gives $`C_\epsilon e^{-c_\epsilon L}`$ as an upper bound. The same single-cube argument at the two endpoints gives

```math
   \Pr(G_L^c)\le C_a e^{-c_a L},\qquad
   G_L=\{v_0\in P,\ v_N\in M\}.                                 \tag{9}
```

For the initial site use its location at $-aL$ and radius $\lfloor aL/16\rfloor$. Boundedness of $`|H_L|/L`$ gives the moment conclusion by splitting at each fixed $\epsilon$. In fact all sites in a compact subset of either open phase have the correct label simultaneously with failure probability $Ce^{-c L}$, by using a common radius proportional to $L$ and summing (4) over at most $(L+1)^3$ centers. These statements also hold uniformly for normals in a sufficiently small compact chart.

For clarity, (8) can also be used without [CP] at a shrinking scale. If $`h_L\to\infty`$ and the raw events defining $`Q_L(h_L/2)`$ have union probability tending to zero, the one-point displacement is smaller than $`h_L`$ with probability tending to one. Equation (7) does **not** supply this input for every $`h_L=o(L)`$.

## 6. Finite-energy lower bounds, including the centered height

Let $`p_0=(1+e^{12\beta})^{-1}`$. The conditional probability that a free spin takes either prescribed value is at least $`p_0`$ for any exterior spins, by the six incident couplings. By successive conditioning any prescription on $n$ free sites costs at most a factor $`p_0^{-n}`$ in probability. In particular if $E$ is increasing and $F$ sets $n$ specified spins to plus, then

```math
                     \Pr(E\cap F)\ge p_0^n\Pr(E).               \tag{10}
```

For fixed exterior, if $E$ is possible at all then it holds for the all-plus assignment. This proves (10) also conditionally on any event depending only on the exterior.

For $`-aL<u<v<aL`$, let $`E_u=\{H_L\ge u\}`$, an increasing event. Take the consecutive vertices with $`u\le d_i<v`$, together with the first vertex with $`d_i\ge v`$. Their number is at most $\sqrt3(v-u)+4$ by counting half-integer levels in each coordinate. If $`E_u`$ holds and $`E_v`$ fails, the last $P$ vertex has an outgoing crossing, hence belongs to $`C_+`$. Making the specified segment all plus must connect its far end to $`C_+`$. Equivalently $`E_u\cap F\subset E_v`$, also when some jump times tie. Consequently

```math
             \Pr(H_L\ge v)\ge p_0^{\sqrt3(v-u)+4}\Pr(H_L\ge u). \tag{11}
```

For any median $`m_L`$ of $`H_L`$, §5 implies $`m_L=o(L)`$. For $`0<t<aL-m_L`$,

```math
      \Pr(H_L\ge m_L+t)\ge\tfrac12 p_0^{\sqrt3 t+4}.             \tag{12}
```

For an independent copy $`H'_L`$, use $`H_L\ge m_L+1`$ and $`H'_L\le m_L`$, and the reverse pair, in $`\frac12\mathbb E(H_L-H'_L)^2`$. This gives $`\mathrm{Var}(H_L)\ge p_0^{\sqrt3+4}/4`$ for large $L$. For any deterministic interval of length less than one, its probability is at most $`1-p_0^{\sqrt3+4}/2`$. Indeed the interval misses at least one of the two half-lines $`(-\infty,m_L]`$ and $`[m_L+1,\infty)`$, and each half-line carries at least the stated excluded mass. This rules out collapse around any deterministic centering at a vanishing scale. Equation (9) transfers these fixed-distance statements up to exponentially small errors if one restricts to genuine crossings. In particular an exceptional endpoint convention cannot account for the lower variance bound, since the height is bounded by $aL$.

For fixed $`0<\epsilon<a`$, eventually $`\Pr(H_L\ge-\epsilon L)\ge1/2`$. Use (11) from $-\epsilon L$ to $\epsilon L$ then subtract (9). For $`2\sqrt3\epsilon\log(1/p_0)<c_a`$ the resulting lower bound is at least $`\frac14p_0^{2\sqrt3\epsilon L+4}`$ for large $L$. Together with §5 this proves (1), even with $`G_L`$ imposed.

For the graph profiles with plus bottom, minus top and $`\nu_3\ge0`$, there is also a direct construction for **every** fixed $`0<\epsilon<a`$. Pick a jump in $(\epsilon L,aL)$, staying a macroscopic distance from the ends. Force its outgoing vertex and a vertical path down from it to the bottom to plus. Force the next vertex and its vertical path up to the top to minus. These paths are disjoint, since the jump either changes horizontal column or goes up by one. The first vertex is in $`C_+`$ and the second is connected by raw minus spins to a pin. Therefore a genuine crossing occurs in the desired interval at cost at most $2(L+1)$ prescriptions. The probability of **some crossing there** is at least $`p_0^{2(L+1)}`$, with upper bound from §5 since a $P$ endpoint at that distance implies $`H_L\ge\epsilon L`$. This last construction does not impose $`G_L`$.

## 7. A maximum over many normals

There is a fixed $`\lambda>0`$ for which, with probability tending to one, at least one of a deterministic family of normals in a compact curved chart has a genuine crossing at distance $\ge\lambda\log L$ in absolute value.

To prove it choose $h=\lambda\log L$. In local coordinates on a small compact rectangle, the tubular map is bi-Lipschitz by shrinking about an interior point with invertible derivative. A grid with sufficiently large fixed spacing in lattice units in the two chart directions gives $m\ge c L^2$ normals whose digital segments are disjoint, even allowing rounding and the split jumps. With failure probability $Ce^{-c'L}$ their endpoints have the correct labels by (9) and the union bound. For each normal use $`E_{-h}`$ from §6 and let $`F_i`$ force its specified short segment from $-h$ to $h$ all plus. Put $`E=\bigcap_i E_{-h}^{(i)}`$, which is increasing. If endpoints are correct and every $`|H_L^{(i)}|<h`$, then $E$ occurs and none of the $`F_i`$ occurs by the deterministic implication of §6.

Apply (10) to $E$ conditional on failures of the other prescriptions, which are exterior events by disjointness. Iteration gives

```math
 \Pr(E\cap\bigcap_i F_i^c)\le(1-p_0^{2\sqrt3 h+4})^m .
```

This tends to zero for $`0<\lambda<1/(\sqrt3\log(1/p_0))`$. No independence of the heights was assumed. This maximum result gives no logarithmic lower bound at a preassigned point.

## 8. A sufficient criterion for the boundary profile

Sections 1–7 take the geometric premise in PC-13165 as given. Here is a way to specify boundary data **conditional on an additional local property of the tension**. It illustrates why a prescribed nonplanar seam alone is insufficient. No global absence of facets is required.

Write $\phi$ for the even, convex, positively homogeneous extension of the [CP] tension and $F(p)=\phi(-p,1)$. Suppose $F$ is $C^4$ near some $`p_*`$ with $`0<\|p_*\|_1<1`$ and $`A=D^2 F(p_*)`$ positive definite. This is an extra assumption, **not verified here** for any particular Ising slope. Put $c=(1/2,1/2)$, $`U(x)=1/2+p_*\cdot(x-c)`$ and $`D=\{|x-c|<1\}\subset\mathbb R^2`$. Choose

```math
 B=A^{-1/2}\mathrm{diag}(1,-1)A^{-1/2},
 \qquad q(x)=\tfrac12(x-c)^TB(x-c).
```

On $D$ solve $\mathrm{div}DF(\nabla u)=0$ with boundary values $U+\delta q$ for small nonzero $\delta$. Take the boundary of the unit cube below this graph to be plus, the part above it minus.

For existence, write $u=U+\delta q+w$ with zero-trace $w\in C^{2,\alpha}(\bar D)$ for $`0<\alpha<1`$. The equation defines a continuously differentiable map into $C^{0,\alpha}$. Its derivative in $w$ at $(0,0)$ is $A:D^2$, an isomorphism by classical Dirichlet theory on the disk [GT, Ch. 6]. The implicit function theorem and $A:B=0$ give $`\|w\|_{2,\alpha}=o(|\delta|)`$. Thus the graph has negative Gaussian curvature near the center, its slopes stay nonzero in the specified neighborhood and it lies strictly between 0 and 1 over the closed unit square. Only this square is used in the Ising problem.

For uniqueness let $`E_*=\{z<u(x)\}`$ in the cube, $n=(-\nabla u,1)$, and

```math
 Z(x,z)=D\phi(n)=(-DF(\nabla u),F(\nabla u)-\nabla u\cdot DF(\nabla u)).
```

Then $\mathrm{div} Z=0$ and $Z\cdot v\le\phi(v)$ with equality for nonzero $v$ only on the positive ray of $n$. Indeed equality at a noncollinear $v$ would give equality along the segment from $n$ towards $v$. Normalizing its last coordinate to one near $n$ would violate strict convexity of $F$ near $\nabla u$. The negative ray gives strict inequality by positivity and evenness.

For a competitor plus set $E$ of finite perimeter, let $g$ and $`g_*`$ be the traces of $`\mathbf1_E`$ and $`\mathbf1_{E_*}`$. The two-color energy is the interior anisotropic perimeter plus $`\int_{\partial\Omega}|g-g_*|\phi(n_\Omega)`$ for $\Omega=(0,1)^3$. By Gauss–Green with traces [AFP, Ch. 3], the interior term is bounded below by $`-\int_{\partial\Omega}g Z\cdot n_\Omega`$. The mismatch term is bounded below by $`\int_{\partial\Omega}(g-g_*)Z\cdot n_\Omega`$. The sum equals the graph energy at $`E_*`$. Equality requires $`g=g_*`$ since neither sign of a cube face normal is parallel to $n$. On the lateral faces this follows from its last coordinate, and on top and bottom it follows from the nonzero horizontal gradient. It also requires the interior outward normal of $E$ parallel to $n$ with positive multiplier almost everywhere for its perimeter measure.

For detail on the last step, $`\partial_z\mathbf1_E`$ is then a nonpositive measure and
$`\partial_i\mathbf1_E=-u_i\partial_z\mathbf1_E`$ for $i=1,2$ in the open cube. Almost every vertical slice is a lower interval by monotonicity, with length $`v(x)=\int_0^1\mathbf1_E(x,z)\,dz`$. Integrating those identities vertically gives $`\partial_i v=u_i`$ distributionally, since the top and bottom traces are 0 and 1. The lateral traces of $v$ equal those of $u$ by integrating the matching traces on vertical faces (or apply Gauss–Green to horizontal test fields independent of $z$). Hence $v=u$ a.e. This proves uniqueness even allowing boundary mismatch. The argument supplies a profile prescription if its local ellipticity and regularity hypotheses can be met.

## 9. What is still missing

At one fixed normal, (11) prevents concentration in arbitrarily small intervals, while (8) controls displacements of order $L$. The missing input is a shrinking-scale bound or a distributional limit strong enough to settle typical deviations. In particular (7) has an unspecified dependence on a **fixed** tolerance. Substituting a vanishing tolerance into it as if the rate were uniform would create an unjustified prediction. Even a law for spatially averaged fluctuations would require a further argument to control a single crossing. No claim of a typical power or logarithm, of universality in temperature, or of priority is made here.

### Sources

* [Physics Commons PC-13165](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13165) and [L. Coquille, J. Stat. Phys. (2015)](https://doi.org/10.1007/s10955-015-1211-3) give the question and its context.
* [CP] R. Cerf and Á. Pisztora, [Phase coexistence in Ising, Potts and percolation models](https://doi.org/10.1016/S0246-0203(01)01083-4), Ann. Inst. H. Poincaré Probab. Statist. 37 (2001), 643–724, [published text](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf), §§1.2 and 2.2. This is the macroscopic probabilistic input.
* [GT] D. Gilbarg and N. Trudinger, [Elliptic Partial Differential Equations of Second Order](https://doi.org/10.1007/978-3-642-61798-0), Ch. 6. [AFP] L. Ambrosio, N. Fusco and D. Pallara, [Functions of Bounded Variation and Free Discontinuity Problems, Ch. 3](https://academic.oup.com/book/53762/chapter-abstract/422178115). These apply only to §8.
* For comparison of settings, [R. Gheissari and E. Lubetzky](https://arxiv.org/abs/1901.04980) study a maximum with planar Dobrushin boundary conditions. [B. Laslier and E. Lubetzky](https://arxiv.org/abs/2611.16943), Theorem 1, treat positive tilt on the torus. Neither planar result is used as an estimate here.
