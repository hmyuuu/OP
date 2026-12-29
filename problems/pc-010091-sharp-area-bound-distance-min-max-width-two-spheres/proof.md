# Distance width on a two-sphere via chords at two scales and boundary distance measures

**Partial result for [Physics Commons PC-10091](https://openrsi.foundation/openrsi-physics/commons/p/PC-010091/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $A$ for area and $W=W_d$ for the infimum of $\max_{u\in S^2} d(\phi_1(u),\phi_2(u))$ over continuous pairs of maps into the metric sphere $M$ whose unordered pair map is homotopic in $\operatorname{Sym}^2(M)$ to $u\mapsto\{F(u),p_0\}$, with $F$ a diffeomorphism and $p_0$ constant. All metrics in the main statements are smooth on $S^2$. A closed geodesic is understood to be nonconstant. Use the following two hypotheses separately.

* **(L)** No closed geodesic is locally length minimizing among nearby free loops.
* **(I)** Every closed geodesic has positive Morse index.

(I) implies (L). The distinction matters for a degenerate zero mode. (L) follows the parenthesis on the card. (I) is the stability convention of [Montezuma and Ribeiro, §1.2](https://arxiv.org/pdf/2503.12477) (MR1).

**Theorem 1.** Under (L),
$$
                 W/\sqrt A < \sqrt{\pi/2}.
$$
Under (I),
$$
                 W/\sqrt A < \sqrt{288/233} .
$$
More precisely, under (L) the second estimate holds unless there is a simple closed geodesic of length $2W$ and index zero, with two opposite points at distance $W$, bounding on at least one side a disk with no intrinsic boundary shortcuts. In this exception the first bound still holds. Strict bounds on individual metrics give non-strict upper bounds on the respective suprema.

**Theorem 2.** Under (I), the sharp bound
$$
                        W^2\le \pi A/4
$$
holds if either a width pair has two minimizing arcs making a closed geodesic, or a balanced triple at width has the following property. Normalize $W=1$. Label the three edges $B,C,Z$ from the same pole and measure distances between each pair of edges intrinsically in the digon between them missing the third edge. Write $f(x,y),a(x,s),b(s,y)$ for the $BC,BZ,ZC$ distances, with arclength parameters in $[0,1]$. For some labeling require that
$$
                 s\longmapsto a(x,s)+b(s,y)
                 \tag{1}
$$
have a unique maximizer for every $0<x,y<1$. Equality in the sharp bound within this class holds exactly for round metrics up to scaling. Section 6 weakens uniqueness to a measure condition and gives a quantitative estimate even with ties. In fact, the sharp **inequality** in the triple case needs only (L).

The estimate under (I) in Theorem 1 improves the general $\sqrt2$ estimate in [Montezuma and Ribeiro, Theorem A](https://arxiv.org/pdf/2611.05315) (MR2). We also obtain an improvement over that numerical bound under (L). Neither constant is asserted optimal. The problem of obtaining the second theorem without its extra condition remains open here.

**Prior work and method.** We use MR1's critical-pair theorem. The marked sweepout across a chord, the two-arc shortcut argument and the doubled-disk rigidity proof below build on [Physics Commons #10671](https://github.com/OpenRSI-Foundation/physics-commons/issues/10671) for PC-10092, in particular its [chords](https://github.com/JD-AI-Research-Labs/physics-commons-pc10092/blob/65f8d8c03eae10d7c9dfb51c5cc7e421553d7a10/chords.md) and [rigidity](https://github.com/JD-AI-Research-Labs/physics-commons-pc10092/blob/65f8d8c03eae10d7c9dfb51c5cc7e421553d7a10/rigidity.md) arguments. That submission uses nonnegative curvature comparison in its area estimate. Here we use a compact sublevel argument for contractions, a two-scale inequality transferring chord deficits between the poles, and a separate integral inequality obtained by coupling boundary distance measures. We give details including the changes for (L). The [PC-10091 submission #14126](https://github.com/OpenRSI-Foundation/physics-commons/issues/14126) treats embedded spheres of revolution by a systolic comparison. No symmetry is assumed here.

## 2. Short disks and the choice of arcs

Normalize by scaling lengths so $W=1$, as is possible by [MR2, Theorem 2.3](https://arxiv.org/pdf/2611.05315#page=5). Henceforth $A$ denotes area in these units. An ordered pair of maps on a sphere of degrees $(1,0)$ gives a sweepout on forgetting order, by the degree classification of sphere maps. We may choose the domain orientation. Such maps with all distances $<1$ contradict compactness and the definition of width.

### 2.1. Contraction lemma

Under (L), let $D$ be a closed disk bounded by a simple geodesic polygon with interior angles at most $\pi$, of perimeter at most 2. The whole boundary may instead be a smooth geodesic of length 2. Every rectifiable loop in $D$ of length $<2$ contracts in $D$ through loops of length $<2$, **provided in the polygon case there is at least one genuine corner**.

Here and below the disk is locally convex. Near a straight side this follows from uniqueness of short geodesics in a convex normal ball, which rules out leaving and recrossing the side. At a corner intersect two such half-neighborhoods. By compactness choose $\rho>0$ so pairs in $D$ at ambient distance $<\rho$ have their unique short segment in $D$, continuously depending on the pair.

Parametrize the given loop with constant speed, of length $\ell<2$. Choose $\ell^2<E_0<4$ and $N$ large with $\sqrt{E_0/N}<\rho/4$. Replace the $N$ equal time pieces by short segments. This is a length-nonincreasing homotopy in the sense of an upper bound by $\ell$, by replacing successively longer initial subarcs of each piece. On cyclic vertex lists in $D^N$ use
$$
                 E=N\sum_i d(p_i,p_{i+1})^2.
$$
The new list lies in the relatively open set $E<E_0$. Minimize $E$ on the closure of its path component, which is compact. The minimizer has $E<E_0$ and belongs to the same component by local path connectedness. It is thus a local minimum there. Each vertex must be the midpoint of its neighbors' short segment. Indeed the two squared distances decrease together in sum towards their unique minimum at this midpoint in a small strongly convex neighborhood (take $\rho$ small for uniform strict convexity), and the movement stays in $D$. Hence a nonconstant minimum traces a smooth constant speed closed geodesic. It cannot touch the boundary, since tangency forces continuation on a side and a genuine corner admits no line through it inside the sector. For smooth geodesic boundary, tangency would give at least length 2. In the interior this would be a local length minimum in the surface. Indeed any sufficiently close shorter loop, parametrized proportionally to length near the given parametrization, would give a nearby vertex list of smaller energy. For uniform closeness with arbitrary speed, the lengths of the $N$ pieces of a sequence of shorter loops converging to the geodesic must converge to the individual geodesic piece lengths by lower semicontinuity and the total length bound. Thus proportional reparametrization puts the vertices close as well. This contradicts (L). The minimum is constant. A path to it in the component gives a continuous contraction by polygons of length at most $\sqrt{E_0}$.

If needed, first interpolate the parameter of a rectifiable loop to its arclength parameter. Explicitly, factor the loop through its normalized cumulative length and interpolate that nondecreasing parameter map to the identity. This preserves the length and the starting mark.

A disk filling obtained this way has first coordinate the contraction, and second coordinate a mark moving on one fixed parameter radius. At the boundary the mark can be any chosen boundary point, constant over the boundary. Distances are bounded by half the loop lengths. Boundary reparametrizations, including pauses, can be inserted by a collar. For a boundary parametrized once, the first coordinate has relative degree one, by the boundary map in homology.

For perimeter exactly 2 with a genuine corner, cut off an arbitrarily small neighborhood of that corner by a short segment. This gives a continuous collar of shortened loops in the disk with length strictly below 2 except at the original boundary. Parametrize so that the chosen mark moves continuously, including when it is the vertex being removed. Then apply the lemma. On the original boundary, a mark for which all distances are $<1$ therefore works throughout the filling. When gluing fillings the second maps below factor through trees of mark parameters, so their degree is zero even if a mark path has a large image.

### 2.2. Arc reduction under (L)

By MR2, Theorem 2.3 (its unrestricted part), there exist $X,Y$ at distance 1 and a selection of $2\le k\le5$ distinct unit-speed minimizing arcs $\alpha_i$ from $X$ to $Y$ with positive weights $\lambda_i$ such that
$$
 \sum_i\lambda_i\alpha_i'(0)=0,\qquad
 \sum_i\lambda_i\alpha_i'(1)=0 .
$$
This is the balance condition. It bounds the size of the selection, allowing additional minimizers. Take an inclusion-minimal such family. Their interiors are disjoint by splicing and smoothness of minimizers. Their cyclic orders at the two ends are reverse, by the topology of disjoint arcs. We claim there are two or three. This adapts the reduction in [MR1, §3.1](https://arxiv.org/pdf/2503.12477#page=25).

First, a proper subfamily of at least three edges in which all consecutive angular gaps are $\le\pi$ at both poles is impossible. No two edges in it form a smooth closed geodesic, by minimality of the full family. Fill every consecutive digon as in §2.1, starting with a corner truncation, marking $X$ on all original boundaries. The first map has degree one by gluing (each disk map is homotopic relative to the boundary to its standard filling). Each mark returns to the common root $X$ on its boundary. Only the original boundary loops have length 2. Since the subfamily does not balance, strict separation in $T_X M\oplus T_Y M$ gives velocities of $X,Y$ decreasing every edge length to first order. Indeed zero in the convex hull would give a balancing subset. Extend to a smooth field on the sphere. Its short positive flow decreases the lengths of all boundary loops uniformly to first order, and also the lengths in a sufficiently thin truncation collar. The first variation is the integral of $\langle\nabla_T V,T\rangle$ over the curve with unit tangent $T$, continuous here since the new segments have vanishing length at the boundary. Apply the flow to both coordinates with the same small time, constant on each parameter circle, positive on the seams and tapering to zero inside these collars. This gives a sweepout with all distances $<1$, impossible.

For five edges, deletion fails the gap test at one pole only at indices where the two neighboring gaps sum to more than $\pi$. There are at most two such indices per pole, since their pairs of gaps must be mutually intersecting in a five-cycle. Thus some deletion works at both ends. For four edges the same count applies. If no deletion works, the two bad indices at one pole must be adjacent, say 1 and 2, and those at the other pole are 3 and 4. At the first pole the negatives of directions 3 and 4 lie strictly inside the arc from 1 to 2 between consecutive directions. In fact, putting direction 1 at angle 0 and direction 2 at $\theta$, the bad tests give $\arg 3>\pi$ and $\arg 4<\pi+\theta$. All original gaps are strictly less than $\pi$ by positive balance and distinctness. Each negative direction is thus a positive linear combination of 1 and 2 with coefficient sum strictly greater than 1 by the strict triangle inequality. Comparing the two coefficients in the balance gives $\lambda_1+\lambda_2>\lambda_3+\lambda_4$. The other pole gives the reverse, a contradiction. This proves the claim. With three edges, the gaps are strictly below $\pi$ at both poles. With two, their union is a smooth simple closed geodesic.

## 3. The two-arc case

Let $\gamma$ be **any** simple closed geodesic of length 2. Call a side accessible if there are loops in its closed disk of length $<2$ uniformly as close as desired to the given traversal of $\gamma$. A side with a shorter inward normal variation is accessible. Throughout this section assume (L). Under (I) both sides are accessible by the positive first eigenfunction of the periodic scalar normal index operator, used with both signs. Positivity follows by minimizing the Rayleigh quotient, taking absolute value and using uniqueness for the second order eigenfunction equation.

Under (L) at least one side is accessible. Take shorter loops arbitrarily close to $\gamma$ and replace their pieces on a fixed sufficiently fine partition by minimizing segments. The resulting broken geodesics are piecewise $C^1$ close to $\gamma$ by smooth dependence on the endpoints and hence are normal graphs over it. Split each graph of height $v$ into the graphs of $\max(v,0)$ and $\min(v,0)$. Their lengths sum to the original graph length plus 2 by the length formula almost everywhere. One has length $<2$. Pass to a subsequence on the same side.

If $p\in\gamma$ has distance $<1$ to its opposite point, it has distance $<1$ to the entire circle. On any accessible side, fill with boundary mark $p$ by a short interpolation from the given traversal to a sufficiently close shorter loop, followed by §2.1. Use the short segments inside the disk for interpolation, tracking the parameter of $p$. All distances in the interpolation are $<1$ by compactness. Thus if both sides are accessible there is no such $p$, since the two fillings would give a forbidden sweepout. This makes the entire circle isometric in the ambient distance, as each subarc of length at most 1 is part of a minimizing semicircle.

Even with just one accessible side, the **other** disk has no intrinsic boundary shortcuts. Otherwise some opposite pair $p,p'$ has intrinsic distance $<1$ in that disk, by extending the shortcut along the boundary. Its shortest intrinsic chord is a simple geodesic in the interior except at the ends by local convexity and geodesic uniqueness at tangency. The chord cuts the disk into two locally convex polygons of perimeter $<2$. Fill both with boundary mark $p$ using §2.1. These agree along the chord. Fill the accessible side with the same boundary mark as above. The resulting sphere has degrees $(1,0)$, again impossible.

We recall the area and equality argument for such a disk $D$ from [#10671, rigidity](https://github.com/JD-AI-Research-Labs/physics-commons-pc10092/blob/65f8d8c03eae10d7c9dfb51c5cc7e421553d7a10/rigidity.md). Glue two copies along the boundary with the arclength shift by 1. The sphere has a free orientation reversing isometry exchanging copies by the identity. The metric is $C^{1,1}$ across the seam, since in Fermi coordinates $dr^2+G^2 ds^2$ one has $G=1$ and $G_r=0$ there. Using isothermal coordinates ([DeTurck–Kazdan, Lemma 1.2 and the subsequent discussion](https://www.numdam.org/item/10.24033/asens.1405.pdf#page=4)) and uniformization, write it as $u^2 g_{\rm unit}$ with continuous positive $u$. Arrange that the isometry is antipodal. Indeed a free antiholomorphic involution exchanging $0,\infty$ has form $z\mapsto c/\bar z$ with real $c<0$, reducible by scaling to $c=-1$.

Any path joining antipodal seam points has length at least 1. Each excursion in a disk can be replaced by the shorter seam arc without increasing length. For infinitely many excursions use arclength parametrization, replace on each excursion interval at constant speed, and use uniform convergence and lower semicontinuity. Every unit great circle meets the seam by antipodal invariance and exchange of sides. Its two halves between those seam points thus give total metric length at least 2. Averaging by rotations gives $2\pi\langle u\rangle\ge 2$, where brackets denote round area average. Hence
$$
             2|D|=4\pi\langle u^2\rangle\ge 4/\pi .
$$
Equality gives constant $u=1/\pi$. With both disks shortcut-free this proves $A\ge4/\pi$ and equality forces curvature $\pi^2$ on both interiors, hence everywhere. With one disk it gives $A>2/\pi$ because the other side has positive area.

## 4. The three-arc obstruction

Use the notation of Theorem 2. For **independent** $x,y\in(0,1)$ we have
$$
               f(x,y)+\max_s [a(x,s)+b(s,y)]\ \ge\ 2 .
               \tag{2}
$$
Here is the marked construction extending the equal-parameter obstruction in [#10671](https://github.com/OpenRSI-Foundation/physics-commons/issues/10671). Each closed digon is locally convex. An intrinsic minimizing chord $L$ between $B(x)$ and $C(y)$ exists by compactness, is geodesic by local convexity and except at its endpoints lies in the interior by the strict angles and uniqueness at tangency. Cutting the corner routes gives
$$
                f(x,y)<\min(x+y,2-x-y),
$$
and the corresponding statements hold in the other digons. Both triangles cut off by $L$ therefore have perimeter $<2$ and are locally convex.

We claim $d(q,Z(s))\ge1$ for some $q\in L$ and $s\in[0,1]$, where $d$ is now ambient. Suppose all these distances are $<1$.

1. Fill the two triangles by §2.1 with marks $X$ and $Y$ respectively. Insert a rectangle with ordered pair $(q,Z(s))$ between their copies of $L$, attaching at $s=0,1$.
2. The rectangle ends at $B(x),C(y)$ leave pauses on the respective sides, with second point traveling from $X$ to $Y$ along $Z$. Put diagonal pairs on $Z$. These data prescribe boundaries on the two remaining disks. For example the first point traverses $B$ with the pause at $x$, then $Z$ backwards. The mark on $B$ before and after the pause is respectively $X$ and $Y$.
3. On a collar of each disk keep the first coordinate and interpolate the second along $Z$ to $Z(1/2)$. Every interior point of $Z$ is at distance $<1$ from every point on these boundaries by the strict corner shortcuts and the side lengths. Remove the pause continuously with the mark fixed. Fill each digon using its genuine corner as in §2.1 with this mark.

This is a sphere, obtained by completing the disk made of the two triangles and rectangle by the remaining disks joined along $Z$. The first map has degree one, e.g. by relative degree on the interior of a triangle since the rectangle collapses to $L$. The second map factors through an interval parametrizing $Z$ with the individual mark paths attached as separate branches at parameters $0,1,1/2,1/2$. This contradicts $W=1$. The two routes to this witnessed pair give
$$
 2 \le 2d(q,Z(s))\le d_L(q,B(x))+a(x,s)+d_L(q,C(y))+b(s,y)
   = f(x,y)+a(x,s)+b(s,y),
$$
where $d_L$ denotes distance along the chord. This proves (2).

**Contact case.** If (2) is equality at any interior $(x,y)$, then there is a simple closed geodesic of length 2. Indeed the two paths just used must both be minimizing of length 1. The maximizing $s$ cannot be a pole by the strict corner shortcuts for $f$, and $q$ cannot be an endpoint by the corresponding strict bounds for $a,b$. The minimizing paths are smooth at $B(x)$ and $C(y)$. In particular any choice of shortest chords giving $a,b$ must have the same continuing tangents there and is unique. At $Z(s)$ their outgoing unit tangents have opposite components along $Z$ by maximization of (1). To see the derivative formula, vary the endpoint by a flow along the side supported near it, using the transported chord as competitor. The reverse bound uses the inverse flow on the perturbed minimizers, which converge in $C^1$ by compactness of unit initial data and uniqueness. The first variations therefore agree. The normal components have opposite signs because the chords lie in distinct digons, and equal magnitudes by unit speed. This proves smooth closure. Disjoint interiors of the digons give simplicity. Under (I), §3 now gives the sharp area estimate and rigidity.

## 5. A two-scale lower bound without curvature comparison

For each choice of starting pole $P$, parametrize all three arcs from $P$. Let $c_i^P(t)$ be the intrinsic chord length between the two points at parameter $t$ on the sides other than edge $i$, measured in their digon. Each function is 2-Lipschitz, vanishes at zero, and is strictly below $2\min(t,1-t)$ for $0<t<1$.

**Slicing.** Coarea for distance from $X$ in each digon gives
$$
              A\ \ge\ \int_0^{1/2}\sum_{P=X,Y}\sum_i c_i^P(t)\,dt.
              \tag{3}
$$
For completeness, a distance level between 0 and 1 contains a continuum joining the two boundary points of that parameter. Parametrize the disk by a planar diamond, poles at opposite vertices, with linear boundary arclength parameters along each broken side. Uniformly approximate the distance by piecewise affine functions agreeing on the boundary, taking nearby levels avoiding vertex values. The two boundary ends must be joined by a level arc. A Hausdorff limit along a subsequence is a connected compact subset of the desired level containing both ends. Its one-dimensional measure is at least the intrinsic chord length by mapping it by intrinsic distance from one end. Local convexity identifies intrinsic and ambient lengths and local Hausdorff measures. Reverse parameters for the second half of the integral.

Suppress $P$ on the input side and take $0<t\le1/2$. Define
$$
 S=\sum_i c_i(t)=3t+E,\qquad
 e=\min_i c_i(t)-t,\qquad H=E+e,\quad K=E-e.
$$
Choose a shortest one of the three chords, say $i$, and let
$F_i^Q(v)=(c_j^Q(v)+c_k^Q(v))/2$ for the other two indices, measured from a pole $Q$. Choose $s$ given by (2) with $x=y=t$, measured from $P$. Put
$$
 (Q,r,\delta)=
 \begin{cases}
  (\text{opposite pole},1-s,0),&s\ge t,\\
  (P,s,1-2t),&s<t .
 \end{cases}
$$
Thus $|t-s|=1-t-r-\delta$. Each of the two distances in (1) is bounded by $|t-s|$ plus the equal-parameter chord in the corresponding digon taken at either end of the parameter interval $[t,s]$ (in either order). Using first both at $t$, then both at $s$, gives
$$
 r+\delta\le u=(t+E)/2,\qquad
 F_i^Q(r)\ge r+\delta+b,\qquad b=(t-e)/2 .
 \tag{4}
$$
Since $F_i^Q(r)\le2r$, we have $r\ge b+\delta$ and $H=2(u-b)\ge4\delta$. Also $3e\le E$, so $E\ge0$, $K\ge0$, and $H+K=2E$.

Transfer (4) to $t/2$ by the 2-Lipschitz bound. If $r\ge t/2$, then
$$
 F_i^Q(t/2)\ge b+\delta+t-r\ge t-H/2+2\delta .
$$
If $r\le t/2$, then
$$
 F_i^Q(t/2)\ge b+\delta+3r-t\ge t-2e+4\delta
                              \ge t-H/2+2\delta .
$$
For $0<v\le1/2$, $K_Q(v)=2\max_i(F_i^Q(v)-v)$. Consequently
$$
                 H_P(t)+K_Q(t/2)\ge t+4\delta .
                 \tag{5}
$$
Apply this at both poles. If the targets $Q$ differ, add. If both target the same pole, one inequality uses $\delta=1-2t$ and we may discard the other by nonnegativity. In either case
$$
 \sum_P [H_P(t)+K_P(t/2)]\ \ge\ \min(2t,4-7t).
$$
Integrating and using nonnegativity,
$$
 \frac{17}{72}
 =\int_0^{4/9}2t\,dt+\int_{4/9}^{1/2}(4-7t)\,dt
 \le \sum_P\left(\int_0^{1/2} H_P+2\int_0^{1/4}K_P\right)
 \le 4\sum_P\int_0^{1/2}E_P .
$$
The last inequality is strict. In (4) we have $r>0$ since $b>0$, and $F_i^Q(r)<2r$ (also $s$ cannot be a pole). Thus $H_P(t)>0$ for $t>0$. Substitution in (3) gives
$$
                   A>3/4+17/288=233/288 .
$$
This proves Theorem 1 in view of §3.

## 6. A sharp estimate with a tie term

Here is a second use of (2). It retains independent chord endpoints and does not use (3). For a function $v$ on the unit square write
$$
 C_v(x,y)=\tfrac12(x+y-v(x,y)).
$$
Call $v$ admissible if $C_v$ is the distribution function of a probability measure $\mu_v$ on the square with both marginals uniform (a copula). Equivalently, $v$ is continuous with boundary data
$v(t,0)=v(0,t)=t,\ v(t,1)=v(1,t)=1-t$ and is submodular,
$$
 v(x,y)+v(x',y')\le v(x,y')+v(x',y)\quad(x<x',\ y<y').
$$
Indeed the rectangle increments of $C_v$ are then nonnegative and the boundary values give the marginals. Such a $v$ is 1-Lipschitz in each variable since increments of $C_v$ lie between zero and the marginal increments. Define
$$
                      D(v)=\int v\,d\mu_v .
$$

### 6.1. The boundary area estimate

Each digon distance $v=f,a,b$ is admissible. The boundary data follow from minimizing sides. For submodularity the two chords on the right have interlacing ends, hence cross. Exchange their tails. Boundary cases follow by continuity.

For each such digon $U$ we have
$$
                         |U|\ge (2/\pi)D(v).
                         \tag{6}
$$
We include the proof to account for singular distance measures. It uses the cyclic distance functions of [Ivanov, *Filling minimality of Finslerian 2-discs*, §§3–5](https://arxiv.org/pdf/0910.2257).

Give $\partial U$ positive orientation along the first side from parameter 0 to 1 and along the second from 1 to 0. Subdivide each into $n$ equal pieces. Let $u_l$ be intrinsic distance from the successive cyclic vertices, with indices modulo $2n$. At almost every interior point, the gradients of these functions are unit vectors in positive cyclic order. In fact differentiability identifies the negative gradient with the initial direction towards the vertex by the unit speed minimizing segment and the Lipschitz bound. These segments have no additional boundary contacts by convexity and the strict corners, and cannot meet again after leaving their common source, by splicing. Their cyclic order follows from the disk topology. Simultaneous negation preserves the order. The determinants of successive gradients therefore sum to at most $2\pi$, since each is the sine of a positive angular increment and the increments sum to $2\pi$. Thus
$$
 2\pi |U|\ \ge\ \sum_l\int_U du_l\wedge du_{l+1}
       =\sum_l\int_{\partial U} u_l\,d(u_{l+1}-u_l).
$$
This Stokes formula for Lipschitz functions follows, for instance, by local Lipschitz extension and smoothing in charts with a partition of unity. The approximants converge uniformly with uniformly bounded derivatives and converge in $W^{1,2}$ in the interior disk including up to the boundary in norm. Boundary integrals converge by uniform convergence and bounded variation, integrating by parts for the error in the differentiated factor.

For a step $x_l\to x_{l+1}$ on the first side, on the same side the integral is $-1/n^2$ by the functions $|x-x_l|$. On the opposite side the contribution is
$$
        2\int_{(x_l,x_{l+1}]\times[0,1]} v(x_l,y)\,d\mu_v(x,y).
$$
Indeed the increment of $v(x_{l+1},y)-v(x_l,y)$ in increasing $y$ is minus twice the strip measure, and the boundary direction is decreasing. Steps on the second side give the transposed strips with the same positive sign by reversing the step and the integration orientation. The error from freezing the endpoint is at most $1/n$ in the integrand. Passing to the limit gives $2\pi |U|\ge4D(v)$, as claimed.

Two identities will be useful. For any admissible $v,w$,
$$
 \int v\,d\mu_w=\int w\,d\mu_v,\qquad
 D(v)-D(w)=\int (v-w)\,d(\mu_v+\mu_w).
 \tag{7}
$$
For the first, take independent samples from the two measures. The probability that the first is smaller in both coordinates equals the reverse probability by inclusion-exclusion since each coordinate comparison has probability $1/2$ and ties have probability zero. This proves the required symmetry of the integrals of the distribution functions. Expansion gives the second identity. Also $p(x,z)=1-a(x,1-z)$ is admissible and $D(p)=1-D(a)$ by reflecting the second coordinate of $\mu_a$. Reflection in the first variable works identically.

### 6.2. An integral inequality for the minimum over one coordinate

Set
$$
 p(x,z)=1-a(x,1-z),\quad q(z,y)=1-b(1-z,y),\qquad
 h(x,y)=\min_{0\le z\le1}\big[p(x,z)+q(z,y)\big].
$$
Equation (2) says exactly $f\ge h$. Write $l(x,y),r(x,y)$ for the least and greatest minimizing $z$, and define
$$
 J=\int (r-l)\,d\mu_h,\qquad
 G=\int (f-h)\,d(\mu_f+\mu_h).
$$
The spread $r-l$ equals the diameter of the maximizing set in (1). These are measurable functions by compactness and continuity (the extrema are semicontinuous in the corresponding directions).

**Lemma.** For arbitrary admissible $p,q$, the function $h$ is admissible and
$$
                   D(h)\ge D(p)+D(q)-J .
                   \tag{8}
$$

To see admissibility, continuity is immediate and the boundary data follow from the 1-Lipschitz bounds by minimizing at the appropriate endpoint. For submodularity take minimizers at $(x,y')$ and $(x',y)$. Use the smaller one at $(x,y)$ and the larger at $(x',y')$. Sorting cannot increase the sum by submodularity of $p$ if their $x$ order changes, or of $q$ if their $y$ order changes.

We prove a conditional distribution assertion, allowing atoms in every conditional measure. Take $(X_0,Y_0)$ with law $\mu_h$. There exists an extension by a variable $Z_1$ such that $(X_0,Z_1)$ has law $\mu_p$ and
$$
                 l(X_0,Y_0)\le Z_1\le r(X_0,Y_0)
                 \quad\text{almost surely}.
                 \tag{9}
$$
Fix a first coordinate $x$ and denote the conditional distribution functions of the second coordinate by $F_{p,x},F_{h,x}$. By disintegration and the fundamental theorem for integrals, for almost every $x$ and simultaneously all rational $v$ in $[0,1]$,
$$
       \partial_x p(x,v)=1-2F_{p,x}(v),\qquad
       \partial_x h(x,v)=1-2F_{h,x}(v).
$$
Fix such an interior $x$. For rational $y$ and any minimizer $z$, compare $h(x+\epsilon,y)-h(x,y)$ with $p(x+\epsilon,z)-p(x,z)$ using this same minimizer. For positive $\epsilon$ the quotient for $h$ is at most the one for $p$, which is in turn at most the quotient at any rational $v<z$ by submodularity. For negative $\epsilon$ the quotient for $h$ is at least that for $p$, in turn at least the quotient at any rational $v>z$. Taking limits gives
$$
              F_{p,x}(z-)\le F_{h,x}(y)\le F_{p,x}(z).
              \tag{10}
$$
At $0,1$ the outward inequalities are automatic, using $F(0-)=0$.

Use the same uniform rank $U_0\in(0,1)$ for the two conditional quantiles of $h,p$, denoted $y_0,z_1$ (quantile means the least argument with distribution function at least $U_0$). For rational $y<y_0$, (10) implies every minimizer at $y$ is $\le z_1$. For rational $y>y_0$ every minimizer is $\ge z_1$. Indeed in the former case $F_{p,x}(z-)<U_0$, and in the latter $F_{p,x}(z)\ge U_0$. For almost every $x$ the $h$ conditional gives zero mass to the endpoints by its uniform marginal. Taking rational limits from both sides and using the closed graph of minimizers proves (9). Sampling $x$ uniformly gives the assertion.

Interchanging roles yields $Z_2$ in the same interval with $(Z_2,Y_0)$ of law $\mu_q$. Use both extensions at once by taking the product of their conditional laws given $(X_0,Y_0)$, which exist on these compact metric spaces. With $l,r$ evaluated at the sample, comparison to the minimizer $l$ bounds $p(X_0,Z_1)+q(Z_2,Y_0)-h(X_0,Y_0)$ above by $Z_1+Z_2-2l$. Comparison to $r$ bounds it by $2r-Z_1-Z_2$. Their average is $r-l$. Taking expectations proves (8).

### 6.3. Consequences

By (6), (7), (8) and reflection,
$$
 \boxed{\displaystyle
 A\ \ge\ \frac2\pi\,[D(f)+D(a)+D(b)]
    \ \ge\ \frac2\pi\,(2+G-J).}
 \tag{11}
$$
This works with any choice of the distinguished edge $Z$. In particular $J\le G$ suffices for the sharp bound. Furthermore the last inequality in (11) is strict if $J>0$. For an interior first coordinate $x$, the function $p(x,\cdot)$ has
$|p(x,z)-p(x,z')|<|z-z'|$ whenever $z\ne z'$. Otherwise a shortest route in the digon could run along the side for positive distance after reaching it from $B(x)$, impossible by transversality or the strict corner angle. The same applies to $q(\cdot,y)$ for interior $y$. Thus whenever $l<r$, at least one of the two comparisons with $l,r$ at the end of §6.2 is strict. This occurs with positive probability if $J>0$.

Under the uniqueness hypothesis $J=0$ since $\mu_h$ has uniform marginals. It suffices that uniqueness hold $\mu_h$-almost everywhere, which can be stronger than Lebesgue-almost everywhere on the square. If $J=0$ and $A=4/\pi$, then $G=0$. Since $f-h\ge0$ and $\mu_f$ is a probability giving full mass to the interior, equality in (2) holds at some interior point. Under (I), the contact case of §4 and §3 force roundness. Conversely the round sphere realizes equality by its antipodal distance width (MR2, introduction), and has the two-arc property. This proves Theorem 2, including rigidity under the more general sufficient condition $J\le G$ in (I).

For instance, on a round sphere one can take meridians separated by $120^\circ$. For interior $B(x),C(y)$ the minor great-circle segment crosses the meridian opposite $Z$ exactly once. This follows by expressing its points as normalized positive combinations of its endpoints and projecting to the equatorial plane. The sum in (1) is 2 minus the sum of the distances from those endpoints to the antipode of $Z(s)$, since the digons are convex round lunes. The unique crossing therefore gives a unique maximum. The argument for (11) itself uses no assumption of spherical comparison.

## 7. Scope of verification

The argument is analytic. The accompanying exact program checks the two branches of (4)–(5) by nonnegative linear combinations, the two-pole assignments, integral and constant comparisons, and finite rational instances of the measure identities, including ties. For the examples, divide the square into $n\times n$ cells and take mass $1/n$ uniformly on the descending diagonal of each cell of a permutation, one per row and column. All ordered pairs of such inputs are checked for $1\le n\le4$. The cost is affine off the selected cells, and on a selected cell is the minimum of two affine planes meeting on its descending diagonal. This follows directly by evaluating the mass of a lower rectangle. In particular the sum defining $h$ is concave on each grid interval of $z$ at fixed $x,y$, so its minimum and outermost minimizers can be computed at grid vertices of $z$. Each of those candidates is affine on each $xy$ cell. The verifier recovers the output permutation from the grid differences and checks a common minimizing candidate at the three vertices of each half-cell. Affinity then certifies that the actual minimum is the predicted interpolation throughout. The candidates minimizing on the open descending diagonal are exactly the ones minimizing at both its ends. Thus the span and the cost integrals can be checked exactly, with costs in units $1/n$ and integrals in units $1/n^2$. The finite instances illustrate (8) and check its signs and normalization. They do not replace disintegration, geometric compactness, or the topology of the sweepouts. The missing step toward the unrestricted sharp result is control of the tie loss relative to the slack or a different area argument. For (L) there is also the one-sided case of §3.

