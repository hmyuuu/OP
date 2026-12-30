# Expanding hard-sphere gases, finite collision expansions and compactness at physical entropy

**Partial Result for [Physics Commons PC-12949](https://openrsi.foundation/openrsi-physics/commons/p/PC-012949/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and conventions

Use Lebesgue measure, a unit torus when periodic, and the unit-mass normalization of the datum. Write $S_s h(y,w)=h(y-sw,w)$. Fix the cross section by the weak formula
$$
 \langle\phi,Q(a,b)\rangle
 =\int dy\,dw\,du\,d\omega\ a(y,w)b(y,u)
 q\, [\phi(y,w+q\omega)-\phi(y,w)],\quad
 q=[(u-w)\cdot\omega]_+ .
$$
Here $d\omega$ is surface area on the unit two-sphere and the partner exits with $u-q\omega$. The normal points from the partner to the tagged center. Both signs in the bracket use the incoming hemisphere. We use total variation norm with no factor $1/2$.

For the canonical result take $N\varepsilon^2=1$, restrict the product of $N$ copies of $f_0$ to admissible centers, and normalize. Write $F_\varepsilon(t)$ for its first marginal. For the grand canonical result weight each admissible product of size $n$ by $\mu^n/n!$, normalize the sum, and take $F_\varepsilon=\mu^{-1}\mathbb E\sum_i\delta_{z_i(t)}$, $\mu=\varepsilon^{-2}$. In the latter convention finite mass other than one is also allowed where indicated. Collisions are elastic and there are no other forces. The physical assumptions below are finite mass, energy, entropy and, in open space, spatial second moment. The moment bounds control the negative part of entropy by comparison with a Gaussian. Assume positive mass.

**Theorem A (an all-time kinetic limit).** In open space set
$$
 h(y,w)= f_0(y,w+y),\quad
 H(w)=\operatorname*{ess\,sup}_{y}h(y,w),\quad
 A=\int e^{2|w|^2}h(y,w)\,dy\,dw,\quad
 M=\int e^{2|w|^2}H(w)\,dw .
$$
Assume the physical hypotheses and
$$
                         A<\infty,\qquad M\le 10^{-5}.                 \tag{1}
$$
Then for both ensembles, including arbitrary finite mass in the grand canonical case, there is a nonnegative mild solution $f$ with datum $f_0$ such that
$$
              \sup_{0\le t<\infty}\|F_\varepsilon(t)-f(t)\|_1\to0 .
                                                                    \tag{2}
$$
It satisfies the renormalized equation, the physical moment bounds on compact intervals and the entropy inequality with collision production. No spatial continuity is imposed.

For example let $h(y,w)=R^{-3}p(y/R)b(w)$, with $p$ proportional to $(1+|y|)^{-6}$ and $b$ proportional to $|w|^{-2}{\bf1}_{0<|w|<1}$, both normalized. Large fixed $R$ gives (1). The finite second moments and entropy follow by radial integration. The density is unbounded, and the physical velocity has infinite third absolute moment and no positive Gaussian moment, since $v=y+w$. Condition (1) is restrictive. It expresses dilution with a Gaussian **integral** in peculiar velocity around an expanding flow. Finite entropy alone gives no such estimate.

**Theorem B (finite-order Boltzmann expansion without Gaussian tails).** On the torus write $h=f_0$, let $L\ge2$ be an integer, and assume the physical hypotheses and
$$
                  \int (1+|w|^L)H(w)\,dw<\infty .                  \tag{3}
$$
In this theorem use unit mass in both ensembles. Define
$$
 B_1(s)=S_s h,\qquad
 B_r(s)=\sum_{a+b=r,\ a,b\ge1}\int_0^s
 S_{s-u} k(u)Q(B_a(u),B_b(u))\,du,\quad r\ge2,                     \tag{4}
$$
with $k=1$, computing only through $r=L$. For $0\le t\le1$,
$$
 \limsup_{\varepsilon\to0}\ \sup_{0\le s\le t}
 \left\|F_\varepsilon(s)-\sum_{r=1}^{L}B_r(s)\right\|_1
 \le C_L t^{L}.                                                     \tag{5}
$$
The constant can depend on the moment in (3). For homogeneous data $h=h(w)$ the $L=2$ assertion needs only the physical bounds. Every limit obtained below then satisfies
$\|f(t)-h-tQ(h,h)\|_1\le C_2t^2$. For data with all the polynomial moments in (3), (5) holds to each finite order. No convergence of this series under (3) is claimed.

In particular, under (3) for $L=2$, for every $C^1$ renormalization $\beta$ with bounded derivative and $\beta(0)=0$,
$$
 \lim_{s\downarrow0}\limsup_{\varepsilon\to0}
 \left\|\frac{\beta(F_\varepsilon(s))-\beta(S_s h)}{s}
                -\beta'(h)Q(h,h)\right\|_1=0.                      \tag{5a}
$$
For $\beta(z)=\log(1+z)$ this recovers the normalized collision term at the initial time from one-particle marginals.

**Theorem C (compactness for all physical data).** In both geometries and both ensembles, using any finite mass in the grand canonical case, on every $[0,T]$ the marginals are relatively compact in $C([0,T];L^1_{\rm weak})$, meaning uniform convergence against each fixed bounded measurable test along a common subsequence. Each limit is strongly continuous in $L^1$, has the prescribed strong initial trace, satisfies the local mass equation and has entropy at each time bounded above by the initial entropy. For every measurable $|\psi(v)|\le C(1+|v|^p)$, $0\le p<2$, the averages $\int\psi(v) F_\varepsilon(t,x,v)\,dv$ are relatively compact in strong $L^1(dt\,dx)$. This also holds with $F_\varepsilon$ replaced by any fixed Lipschitz function of it vanishing at zero, without identification of the nonlinear weak limit.

**Theorem D (the weaker reading of chaos is false).** For any spatially homogeneous probability density on the torus with finite energy and entropy there are symmetric preparations with its exact first marginal, independent velocities, uniformly bounded specific entropy and a fixed positive interval on which every $k$-marginal differs from the stationary product by $O(k^2/N)$ in total variation, uniformly in time. The interval depends on the mean speed. For an explicit unbounded heavy-tailed example the stationary limit violates the renormalized equation. This addresses the reading that allows arbitrary chaotic preparations. Theorems A–C concern the distinguished product preparations and are unaffected by this obstruction.

### Relation to previous work and dependencies

The ordered clustering collisions, the representation in relative translations and the cancellation of irrelevant signed edges are based on [arXiv:2205.04110, §§II–IV, especially (38)–(44), (65)–(67) and (84)–(87)](https://arxiv.org/pdf/2205.04110). We detail the versions needed below. [Earlier global rare-gas estimates, §4.5](https://www.math.ens.psl.eu/~ffougeres/Ferns_files/Cercignani%2C%20Illner%2C%20Pulvirenti.%20The%20Mathematical%20Theory%20of%20Dilute%20Gases.pdf#page=95) and [arXiv:1605.00589, §§6, 10](https://arxiv.org/pdf/1605.00589) provide near-vacuum context. Compare also the physical-velocity assumptions in [arXiv:2408.07818, Theorem 1](https://arxiv.org/pdf/2408.07818) and the spatial supremum inside a Gaussian velocity integral in [arXiv:2610.31570, §1.2](https://arxiv.org/pdf/2610.31570). For the distinction between chaotic marginals and preparation at collision scales see [arXiv:1612.03722](https://arxiv.org/abs/1612.03722).

The proposed advances here are the shrinking-diameter expansion with a summable peculiar-velocity bound and uniform strong convergence, the finite stopping estimate (5) with a moment-dependent closure, the physical-entropy compactness statement and the quantitative canonical construction in §8. The mechanism of suppressing forward hits is already present in [arXiv:1612.03722, §4](https://arxiv.org/pdf/1612.03722). None of these is taken as an external kinetic limit theorem. Priority is subject to review.

We use the classical [almost-everywhere hard-sphere flow theorem](https://www.math.columbia.edu/department/probability/seminar/Spohn3.pdf) (finite systems, both geometries). Except on null sets the flow is invertible and volume preserving with finitely many nongrazing binary collisions on bounded intervals and no simultaneous collisions. The same facts apply to isolated subsets. For clarity, the local null-set argument works on either geometry. Bound total energy and initial positions on a box and fix a finite time horizon. The regular flow up to any finite collision index preserves volume by free flight and equality of incoming and outgoing absolute normal flux. In time and incoming boundary coordinates the Jacobian back to the initial state is the absolute normal speed. The images in these coordinates for different successive collision indices are disjoint by backwards uniqueness. Their total flux is finite on the enlarged position box and bounded energy shell, so the integrated number before any cutoff is uniformly finite. Singular first contacts have zero flux by grazing or boundary codimension, and one iterates over the finite prefixes and exhausts the boxes. At fixed deterministic times contact has probability zero. Other inputs are standard measure theory, Fourier analysis and compactness results explicitly used below.

## 2. A finite time change for expansion

For Theorem A use
$$
 s=\frac{t}{1+t},\quad d=1-s,\quad y=dx,\quad w=(1+t)v-x,
 \qquad x=y/d,\quad v=y+dw.
$$
Phase volume is unchanged. Free motion is $dy/ds=w,\ dw/ds=0$. The exclusion diameter is now $\varepsilon d$. At contact $y_i-y_j=\varepsilon d\omega$, the change of $w_i$ is $q_\varepsilon\omega$, that of $w_j$ its opposite, with
$$
 q_\varepsilon=(w_j-w_i)\cdot\omega-\varepsilon>0,\qquad
 \Delta\sum |w_i|^2=-2\varepsilon q_\varepsilon .                  \tag{6}
$$
Indeed $v_i-v_j=d(w_i-w_j+\varepsilon\omega)$. The physical normal speed and the boundary speed in $s$ therefore give exactly the same incoming condition. Even an arbitrary number of internal recollisions cannot increase the transformed energy.

We treat both Theorems A and B with $d(s)=1-s$ or $d=1$, respectively, $k=d^2$, and $s\le1$ (strictly below 1 in the expanding case). In the fixed case use $q_\varepsilon=(w_j-w_i)\cdot\omega$ on approach. Denote transformed marginals by $G_\varepsilon$. The desired transformed kinetic equation is
$$
                       (\partial_s+w\cdot\nabla_y)g=kQ(g,g).         \tag{7}
$$
Indeed $ds/dt=d^2$, relative speed scales by $d$ and $dv_*=d^3dw_*$ at fixed $x$. Thus the physical collision operator is $d^4Q(g,g)$. This change of variables works for integrable mild equations by following characteristics.

## 3. An exact stopped expansion

We give the construction to specify the remainder even when no infinite expansion is justified. In this section $H\in L^1$. Write $Z_n$ for the integral of the restricted initial product of size $n$, $Z_0=1$. For unit mass and $n\le N$, successive insertion gives
$$
 1-c\varepsilon\le Z_n/Z_{n-1}\le1,\qquad c=(4\pi/3)\int H.
                                                                    \tag{8}
$$
Here and below take $\varepsilon$ small. In the canonical argument we allow any size $1\le n\le N$ at the same diameter.

Fix the time horizon $s$. A component is a connected component of the graph of all collisions through $s$, including singletons. For a specified subset to be a component, its isolated motion must be internally admissible and connected, and no cross pair may overlap initially or meet through $s$ in the two isolated evolutions (subset and remainder). This is an equivalence by considering the first cross contact. Call an initial overlap or first such encounter a hit. Order hits by time, breaking ties by a fixed lexicographic order on the unordered label pairs. We may assign independent continuous ranks to the labels first, using their ranks for this order and averaging afterwards. Only relative ranks within any selected set enter its internal tests.

Start with the component of label 1, or a distinguished particle in the grand canonical sum. Record its full isolated paths and the observable at its distinguished endpoint. The integration over the remaining labels uses an independent normalized gas multiplied by a void indicator requiring no hit against the recorded paths. The following recursion is applied to the void probability.

* Recorded groups each have a permitted initial segment of the ordered hit keys against the remaining gas. Initially this segment is unrestricted. Write the void probability as one minus the probability of at least one permitted hit.
* In the latter term select the earliest permitted hit and the **whole component** $B$ of its outside endpoint in the remaining gas. Insert $B$ with its isolated connected weight. Keep the condition that the selected hit is the earliest permitted one between $B$ and the previous groups. Mark its edge negative.
* For the new remainder impose the old permissions intersected with keys strictly earlier than the selected key, and unrestricted permissions for hits against $B$. Require the resulting void. This is exactly the preceding condition against other components together with the isolation of $B$. In particular other hits between recorded groups are never interpreted as scattering events.

For precision, let $V_m(P)$ denote the void probability for the recorded paths and permissions $P$ against a normalized $m$-label gas. Let $dW_B$ be the restricted product on $B$ times the indicator of isolated connectivity through $s$. Let $e(P,B)$ be the least permitted hit key between $P$ and $B$, or $+\infty$ if absent, and $P[B]$ the updated list in the last step. With ranks fixed and the remaining labels understood, the recursion is
$$
 V_m(P)=1-\sum_{\varnothing\ne B\subseteq [m]}
       \frac{Z_{m-|B|}}{Z_m}
       \int dW_B\,{\bf1}_{e(P,B)<\infty}\,V_{m-|B|}(P[B]),
       \qquad V_0=1 .
$$
Indeed, if the earliest hit goes to the component $B$, then every other component avoids $B$ and has no earlier permitted hit with $P$. Conversely these two tests make $B$ that very component. The root formula sums the analogous positive weights $Z_{n-|A|}/Z_n\int dW_A$ over $A\ni1$, multiplying inside the integral by the endpoint observable and the void against $A$. Under grand canonical sampling, sum instead over sizes $b\ge1$ with factor $\mu^b/b!$ in the void recursion, averaging the new ranks independently, and sizes $a\ge1$ with factor $\mu^{a-1}/(a-1)!$ for the root. These identities follow by choosing the subset at each fixed total size and summing the remaining product with its factorial weight. The nonvoid probabilities at each step are finite even when the separate connected weights summed without voids would diverge.

Positive edges within each inserted group record precisely the collisions joining previously distinct components in chronological order. Their union with the negative edges is a tree on the selected labels. For fixed isolated paths and a candidate signed tree there is at most one insertion order. Contract its positive groups, begin with the distinguished group, and at each stage choose the **largest** key among the tree edges from inserted to uninserted groups. Indeed every still pending edge from an old group must have a smaller key than the next chosen edge, by the new cutoff. Any violation of the required eligibility or first-hit tests discards the term. This gives multiplicity one even for initial overlaps.

Let $I_{r,\varepsilon}(s)$ be the signed endpoint measure of the terminal terms on a *fixed* set of $r$ labels with label 1 distinguished. A terminal term takes the one in the recursion. Integrate the product of their $h$'s, all the indicated internal and hit tests, and sign $(-1)^{\#\text{negative}}$, averaging ranks. Define
$$
 C_{r,\varepsilon}=\frac{\varepsilon^{-2(r-1)}}{(r-1)!} I_{r,\varepsilon}.
$$
In particular $C_{1,\varepsilon}=S_s h$. The terminal sum for the size $n$ tagged law is
$$
 \sum_{r=1}^n b_{n,r}C_{r,\varepsilon},\qquad
 b_{n,r}=(n-1)_{r-1}\varepsilon^{2(r-1)}Z_{n-r}/Z_n,                 \tag{9}
$$
where $(n-1)_{r-1}=(n-1)!/(n-r)!$. There are $\binom{n-1}{r-1}$ ways to choose the other labels. Successive partition function ratios telescope. Thus $b_{n,r}\le2^r$ for $n\le N$, and $b_{N,r}\to1$ at fixed $r$. For grand canonical insertion all $b_r=1$, since selecting ordered labels cancels the factorial and leaves the same normalized exterior ensemble, with one factor $\mu$ canceled by the distinguished normalization. This identity may first be stopped after any finite number of labels. For unrestricted summation one needs absolute bounds also on the nonterminal terms. Taking the first term crossing a label cutoff, the remaining void probability is at most one, so it is bounded by the same unsigned tree integrals on the selected labels. This observation also covers an oversized initial component. We use it under (1). Under (3) we keep the actual large components instead, as detailed in §6.

## 4. Tree measure and its limit

### Relative translations and bounds

Put $r=m+1$ and $E=\sum_{i=1}^r|w_i(0)|^2$. Use the initial position of label 1 and the initial position differences on a tree as coordinates. Leaf elimination gives unit Jacobian, also for Haar measure on the torus. Order all selected edges by their physical event times. For an initial overlap use an independent dummy time in $(-\varepsilon,0)$ of density $1/\varepsilon$, solely to order its integration. The previous rank convention still governs eligibility.

Before each edge its two endpoint components in the preceding forest have known paths up to independent translations. Within each positive subgroup evolve by the isolated dynamics, including any internal recollisions. A negative link fixes a relative translation but leaves both dynamics independent. The positive subgroups of the prefix are precisely those that have already merged by actual collisions within their respective inserted groups. Later positive edges impose no change before their time. This gives a triangular reconstruction even when negative links occur earlier than some internal mergers.

For a positive-time edge let $D(u)$ be the relative displacement from initial positions up to time $u$ of endpoints $i,j$, oriented consistently, say $i<j$. The new initial position difference is
$\varepsilon d(u)\omega-D(u)$. On the incoming side its volume element is
$$
                 \varepsilon^2 d(u)^2
          [(w_j(u^-)-w_i(u^-))\cdot\omega+\varepsilon d'(u)]_+
                 \,du\,d\omega .                                  \tag{10}
$$
The two tangential derivatives give the area factor and the time derivative gives the normal flux. At an initial overlap the difference is $\varepsilon b,\ |b|<1$, with element $\varepsilon^2\,du\,db$ including the dummy time. On the torus take differences modulo the lattice. For each prescribed edge the first relevant meeting is selected, so the substitutions are one-to-one on retained pieces. Equivalently apply the area formula on free-flight pieces, retaining only the required first crossings. Multiple wraps cause no additional factor. Reconstruction can discard invalid histories at any stage. On regular prefixes the free-flight pieces are smooth, and the restricted substitutions avoid grazing. Null exceptional sets for the forward substitutions follow from the flow theorem, Fubini for isolated groups, and zero flux for tangencies.

After stripping $\varepsilon^{2m}$, at any fixed next time the sum of the integrated weights over choices of edge and sign is bounded by
$$
                         64r(r+E).
$$
Indeed the positive-time sum is at most $8\pi(r-1)\sum_i |w_i(u^-)|$, using (6) and its fixed-diameter version. Before choosing the endpoints propagate all current positive subgroups independently to that time. The negative-time bound uses the volume $4\pi/3$ per pair. These bounds apply to each prefix, regardless of later eligibility tests. Successive summation, with time simplex volume $(s+\varepsilon)^m/m!$, gives the unsigned bound before the factorial of (9). For fixed $r$ we can instead use $C(r)(1+\sqrt E)^m$ for the product of fluxes, directly from (10).

Integrate the root translation using $J(w)=\int h(y,w)\,dy$ at label 1 and $H$ at the others. The displacements are independent of the common translation. Take versions with $0\le h(y,w)\le H(w)$ everywhere outside a velocity null set. Here $dW=\prod_i dw_i(0)$. This gives, including the outer factorial,
$$
 \|C_{r,\varepsilon}\|_{\rm abs}
 \le \frac{[64(s+\varepsilon)r^2]^m}{(m!)^2}
       \int e^E J(w_1)\prod_{i=2}^r H(w_i)\,dW .                    \tag{11}
$$
The left side counts unsigned histories, also bounding cut branches with voids dropped. Here $(1+E/r)^m\le e^E$. One may include $e^{|w_1(s)|^2}$ by using $e^{2E}$ on the right. As $r\le2m$ and $m!\ge(m/e)^m$, we have $r^{2m}/(m!)^2\le36^m$ for $m\ge1$. Thus (1) and (9) bound the weighted terms by
$$
                          2A (9216 M)^m.                            \tag{12}
$$
The ratio is strictly below one. This controls all sizes including sizes comparable to $N$.

### Fixed trees in the zero-diameter limit

With (1), or (3) and $r\le L$, each $C_{r,\varepsilon}(s)$ converges in total variation to the signed point-tree expression described next, uniformly in the horizon. Terms containing dummy times tend to zero by the fixed-size bound and their time volume. For the other terms set $\varepsilon=0$ in (10) after stripping off its square. At each event the two centers coincide. A positive edge acts by the ordinary equal-mass reflection, a negative edge has no effect. Integrate all signed labeled trees with their edge times in the horizon, once per ordering, with overall factor $1/m!$.

In formulas, for an ordered tree $\mathcal T$ and signs $\sigma_e\in\{-1,1\}$, let $Y_i$ be the initial centers relative to label 1 obtained from the point meetings. Let $(Y_*,W_*)$ be the endpoint of label 1 when it starts at zero. The tree contribution to a test $\phi$ is
$$
 \frac{\prod_e\sigma_e}{m!}\int
   \phi(y+Y_*,W_*)\prod_{i=1}^r h(y+Y_i,w_i(0))
   \prod_{e=(i,j)}\left\{k(u_e)
      [(w_j(u_e^-)-w_i(u_e^-))\cdot\omega_e]_+\right\}
          \,dy\,dW\,d\mathbf u\,d\boldsymbol\omega ,
$$
where $0<u_1<\cdots<u_m<s$ in edge order. The incoming hemisphere is imposed by the flux. We justify this formula in four steps.

1. For distinct positive times and fixed signs the point paths can be constructed in chronological order, translating the previous components to meet. Velocities are piecewise orthogonal linear images of $W$. Outside a null set there are no tangencies and no other meetings, including those of different positive groups. To see the latter assertion, lift the paths. For a pair that is not an edge, on a given flight interval a meeting modulo a lattice vector $a$ requires the intercept of their relative line minus $a$ to be parallel to its slope (including a zero slope in this necessary test). The cross product is polynomial in velocities, normals and times on the given ordering, using the reflection formula even outside the incoming hemisphere. It is not identically zero. Choose all normals perpendicular to a common plane of velocities. There are then no velocity changes. The initial difference along the tree path is the sum of oriented relative velocities times the negatives of the corresponding times. An interior vertex velocity has a nonzero coefficient equal up to sign to a difference of distinct times. Vary this velocity transversely to the endpoint difference. This works for each $a$, including zero.
2. For an edge pair the same planar test excludes all $a\ne0$ by choosing relative velocity nonparallel to $a$, using the lift with prescribed meeting at zero separation. For $a=0$ the adjacent straight segments at the scheduled meeting have nonzero relative speed almost surely, hence no second zero. On a more distant segment with no intervening positive event changing an endpoint the same reasoning applies. Otherwise make only one intervening such reflection effective, with the edge's own reflection ineffective. Choose planar velocities and perpendicular normals except for that one reflection involving a third label. Its normal in the plane can change the relative direction to a nonparallel one, since the third velocity is free. The line beyond this deflection misses zero because the deflection was at a distinct time. This test works on either side of the scheduled meeting. It proves nonidentity of the polynomial test in all remaining cases. For open space only $a=0$ is needed. Nonzero real analytic functions on the connected parameter manifold have null zero sets. The normal-speed exclusions likewise follow from invertibility of the velocity transform before the event. Countably many lattice vectors and finitely many segments suffice.
3. For an incoming regular point history, reconstruct using (10) and (6), tentatively performing only the listed positive scatterings. These paths converge uniformly in position on the full unit interval, with velocities converging on each flight. Off small neighborhoods of prescribed meetings all unlisted approaches are excluded by positive separation. Near a positive meeting the backward incoming and forward outgoing lines separate from the moving boundary, by strict normal speed and convexity of distance minus the linear diameter. Near a negative meeting only the incoming crossing is used, and the two groups pass through one another. Thus the tentative internal evolutions are correct for small diameter and all required first-hit tests hold. A signed tree with only its indicated cross hits has exactly one allowed recursion order. At each step the largest frontier key is eligible, since older pending keys survived every previous cutoff, and the new group had no other hit with the inserted groups by acyclicity. At parameters with an outgoing prescribed crossing the incoming weight vanishes eventually, up to the null grazing cases. This proves the almost-everywhere geometric assertion with all time cutoffs, since the horizon only has to contain the prescribed events. For the expanding geometry the endpoint 1 is used only for these finite tentative lines, with all prescribed times strictly below 1.
4. We explain the strong convergence in the presence of merely measurable data. In the common integration coordinates the initial arguments are $y_i=y_1+D_i^\varepsilon(W)$ with event parameters suppressed. For almost every $W$ their shifts converge on accepted histories. Products converge in $L^1(dy_1)$ by translation continuity, telescoping and the bounds $H(w_j)$ on the other factors. A dominating integral uses $J(w_1)\prod_{j>1}H(w_j)$ times the fixed-size velocity bound. This also controls exceptional histories by dominated convergence. In open space use (1), on the unit torus $J\le H$. Thus the parameter densities, including geometric tests and weights, converge in $L^1$. More explicitly one may remove the common indicator that the last listed time lies below the horizon, declaring the difference zero for earlier horizons. On each regular incoming history the tests eventually succeed on the whole eligible range. On histories violating the hemisphere, consider the first such event. Before it only the scheduled events can occur for small diameter by the same separation argument on that prefix. Its flux then vanishes. The integrable bound therefore controls even the supremum of the integrated-in-$y_1$ errors over the eligible horizons. To compare the two endpoint pushforwards one can now use the limiting density. On the good set with no extra collisions, write $w_i(0)=b+\xi_i$, $\xi_1=0$. A common boost leaves all relative paths unchanged, so the endpoint is
$$
                  (y_1+s b+D^\varepsilon,\ b+U^\varepsilon).
$$
The shifts are independent of $y_1,b$. Undo the final shear by $S_{-s}$ on measures. The resulting translations of the two root variables converge uniformly in the horizon containing the events. Conditional $L^1(dy_1\,db)$ translation continuity and domination by twice the conditional norm prove uniform total variation convergence. Equivalently extend the tentative affine paths over rejected parameters and use the preceding vanishing error in their densities. Integrating the supremum bound over the other parameters handles the varying horizon indicator.

### Cancellation and the kinetic coefficients

From label 1 retain exactly the paths in the tree with strictly decreasing edge times away from 1. If any edges remain outside this subtree, choose the **latest edge in the entire tree outside the retained subtree** (ties have measure zero). No later edge can share an endpoint with it. Indeed a later retained edge at an endpoint would make the chosen edge retained too, by the unique path toward 1. All other later edges outside were excluded by maximality. Hence its outgoing velocities affect no further event, the incoming reconstruction of all relative positions is identical and the root never participates in this edge. Flipping this particular sign gives identical integrands with opposite signs. This is the involution used here.

For a fully decreasing tree cut the latest edge, which necessarily involves 1. If the two sides have sizes $a,b$, the second has a distinguished partner. There are $\binom{r-1}{a-1}b$ choices. After dividing by $(r-1)!$ this gives $1/((a-1)!(b-1)!)$. Each ordering of times inside the two earlier trees is integrated independently, since the interlacings tile the product of the two simplices up to ties. The relative translation at the cut simply identifies the two endpoint positions at that time with unit Jacobian in the common translation. The two signs are precisely the gain and loss in the weak formula, and (10) gives $k(u)q$. Free flight after the cut gives (4). Thus
$$
                 C_{r,\varepsilon}\longrightarrow B_r
                    \quad\text{uniformly in }L^1.                   \tag{13}
$$
In particular $\int B_r=0$ for $r\ge2$.

For use of these products at the same spatial point, one can first disintegrate each tree in its endpoint variables by the common translation and boost above. Replacing all initial factors by $H(w_i)$ gives a spatially constant velocity majorant $P_r(w)$ for the absolute point trees at that horizon. Its weighted integral under (1) is bounded by $M(4608 M)^{r-1}$ with weight $e^{|w|^2}$, by (11) with $J$ replaced by $H$ and the spatial integral omitted. Under (3) the analogous finite bound holds with weight $1+|w|^{L-r+1}$, since the product of fluxes costs degree $r-1$. Thus the cut and all bilinear integrals through the indicated orders are absolutely integrable. These bounds also show by (4) and strong continuity of free streaming that each $B_r$ is continuous into $L^1$.

## 5. Completion of Theorem A

By (12)–(13), $G_\varepsilon\to g=\sum_{r\ge1} B_r$ uniformly in $L^1$ for $s<1$. This proves positivity, mass and (2). The series converges also with weight $e^{|w|^2}$ in the spatial supremum integrated in velocity and in full phase $L^1$. For the full weighted assertion about the series use (11) directly for the point trees. For example, integrating both signs in $Q(a,b)$ costs at most
$$
 8\pi\iint (|w|+|u|)\|a(\cdot,w)\|_1\|b(\cdot,u)\|_\infty\,dw\,du .
$$
Consequently (4) sums to the mild form of (7). The physical density is continuous into $L^1$ on each finite interval by continuity of linear volume-preserving changes of variables. Absolute continuity on almost every free characteristic gives the renormalized equation by the one-variable chain rule, in particular for every $C^1$ renormalization vanishing at zero with $|\beta'(z)|\le C/(1+z)$. Physical energy and spatial second moments are bounded on compact intervals by passage from the particles using §7 below.

We include details for entropy production, since an integrated velocity envelope does not give a pointwise bound. Write
$$
 \mathcal D(g)=\tfrac14\int q\,(a-b)\log(a/b)
                  \,dy\,dw\,du\,d\omega,\quad
 a=g(y,w)g(y,u),\quad b=g(y,w+q\omega)g(y,u-q\omega).
$$
Use the lower semicontinuous conventions at zero, with value zero when both vanish. We prove
$$
        \int g(s)\log g(s)+\int_0^s k(\sigma)\mathcal D(g(\sigma))\,d\sigma
                        \le\int h\log h.                            \tag{14}
$$

Approximate $h$ by
$$
 h_j=\min(h,j){\bf1}_{|y|+|w|\le j}+j^{-1} e^{-4(|y|^2+|w|^2)} .
$$
Use the arbitrary-mass grand canonical construction for these data. For large $j$ their common dominating datum $h+j_0^{-1}e^{-4(|y|^2+|w|^2)}$ has $M\le2\cdot10^{-5}$, still giving (12) with ratio below one. Their initial entropies converge by dominated convergence for the positive part, and the Gaussian comparison for the negative part. Their solutions $g_j$ converge in $L^1$ at each horizon and in spacetime by the summable common tree majorant and fixed-tree dominated convergence (use the common root translation for almost-everywhere convergence). Their spatial second moments are uniformly bounded on $0\le s<1$. Indeed along particle paths $ |y_i(s)|^2\le 2|y_i(0)|^2+2\int_0^s |w_i(u)|^2du$, and (6) and the initial grand canonical insertion bound by $h_j$ give the assertion after passage to the limit.

Here are useful integrability details for each fixed $j$.

* The $r$-th absolute point-tree term has supremum at most $K_j^r$ for some finite $K_j$, uniformly in $s$. To see this, dominate each initial factor by $C_j e^{-4|w_i|^2}$. For fixed event times, normals and signs, the final velocity vector is an orthogonal linear image of the initial one. Use all final velocities as variables and fix the first. To justify bounding the tree sum at a fixed output, sum **backwards** in decreasing time, starting with the final vector. Each possible inverse scattering is orthogonal and its flux in absolute value is the outgoing absolute normal speed. For a negative edge the velocities are unchanged. Thus the same sum bound $64r(r+E)$ holds at each reverse step, now with final energy $E$. Drop eligibility predicates. The $e^E$ from (11) leaves an integrable Gaussian in the other $r-1$ final velocities. The two factorials and the bound on $r^{2m}$ give the assertion. Together with geometric decay in weighted $L^1$, this yields $\sup_s\int e^{|w|^2}g_j^{1+\delta_j}<\infty$ for a sufficiently small $\delta_j>0$, by the triangle inequality in weighted $L^{1+\delta_j}$.
* Also $\sup_s\int(1+|y|^2)(1+|w|)g_j<\infty$. In a tree the distinguished label moves at speed at most $\sqrt E$. Use $ |y_1(s)|^2\le2|y_1(0)|^2+2E$ in (11), replacing $J$ by the spatial second-moment integral of $h_j$ where necessary. The remaining polynomial in $E$ is absorbed by $e^E$ beyond the first exponential in (11). The required weighted initial integral is finite for fixed $j$.
* The loss frequency is bounded by $C(1+|w|)$ by the spatial supremum estimate. The mild equation with nonnegative gain and the Gaussian floor therefore give $\log^- g_j\le C_j(1+|y|^2+|w|^2)$ almost everywhere along characteristics. Both gain and loss are integrable against this bound by the preceding moment estimates, conservation of pair energy and the spatial supremum estimate with Gaussian velocity weight. For the loss, integrability against $\log^+ g_j$ follows from the $1+\delta_j$ estimate. For the gain apply the chain rule along free characteristics to the primitive vanishing at zero of $\min(\log^+ z,R)$. The final integral of the primitive and the integrated weighted loss bound the integrated weighted gain uniformly in $R$. Monotone convergence gives the remaining integrability, with the factor $k$ included.

Thus the entropy chain rule for $g_j$ is justified by truncating the logarithm above and below and passing to the limit. Exchange the two particles and apply the pre/post change of variables with reversal of the normal. These transformations preserve the flux measure, giving (14) with equality for $g_j$. At a fixed final time, entropy is lower semicontinuous here. For example compare with a reference proportional to $e^{-\eta(|y|^2+|w|^2)}$, use the uniform moment bound and then let $\eta\downarrow0$. A subsequence converging almost everywhere in spacetime also converges at pre- and post-collision arguments almost everywhere for the flux measure by the same change of variables. Fatou proves (14). Finally $dx\,dv=dy\,dw$ and $\mathcal D(f(t))\,dt=k(s)\mathcal D(g(s))\,ds$, by the velocity and spatial Jacobians of §2. This completes the renormalized-solution assertion.

## 6. Stopping with just an $L$-th moment

This section proves Theorem B. Fix $s\le1$. In a real gas over this interval call a component large if its size exceeds $L$. For canonical size $n$ put $p_n=\mathbb E(\#\text{ labels in large components})/n$ with $p_0=0$. Put $p=\max_{n\le N}p_n$. For the grand canonical proof use instead $p=\mu^{-1}\mathbb E(\#\text{ labels in large components})$, with no maximum. We use the relevant normalization in each argument.

**Cost of testing against the real large components.** At every time $u\le s$ the normalized expected sum of $1+|w_i(u)|$ over labels in large components of the full interval is at most
$$
                              C_L p^{1-1/L}.                        \tag{15}
$$
Indeed their total energy is conserved as a set, since they never interact with its complement. Their normalized expected initial energy is at most $C_L p^{1-2/L}$ by Hölder, using the $L$-th initial moment. At $L=2$ use the full initial energy. This moment is bounded uniformly by (8) and one-label insertion, or by the grand canonical insertion bound $h$. Cauchy–Schwarz with the counting and probability measures together gives (15), since $p\le1$. No high moment of a scattered velocity is assumed.

Retain the tagged law only on the event of a small initial choice of component (the distinguished component over the whole interval has size at most $L$). Its omitted mass is exactly $p_n$ or $p$. Expand the void as in §3 while the selected size is at most $L$. The terminal polynomial is (9) through $\min(n,L)$, or $\sum_{r\le L} C_{r,\varepsilon}$ for the grand canonical law. There are two sorts of discarded branches.

1. The next component is small but crosses the cutoff. The previous $r\le L$ labels and the new $b\le L$ labels carry $r-1$ and $b-1$ tree links respectively and one cross link. Drop the new void and other restrictions for an upper bound. The cross link costs at most $C(1+\sqrt{E_r}+\sqrt{E_b})$ after removing the geometric factors, with energies of the two blocks. Each block thus needs degree at most its own size. Use (3), the fixed-size time volumes and the bounded coefficients in (9). This is at most $C_L(s+\varepsilon)^{r+b-1}\le C'_L(s+\varepsilon)^L$, including dummy times. There are finitely many such choices at fixed $L$.
2. The next component is large. Do **not** integrate its connected weight without the exterior void. Given the previously recorded paths, the probability that the first permitted hit comes from such a component is bounded by the expected number of its possible hitting pairs in the actual normalized remaining gas, counting each pair at most once. Drop the key restrictions. For any fixed background trajectory $Y_i$ and recorded trajectory $y+D_j$, the volume in their common recorded translation $y$ causing a hit is at most
$$
          (4\pi/3)\varepsilon^3+
          4\pi\varepsilon^2\int_0^s
                          (|w_i(u)|+|D_j'(u)|)\,du .
$$
This follows by sweeping the contact sphere, with the initial ball included. It holds on the torus by projection. Bound the recorded input factors by $\prod H$ before the translation integral. Sum over real large labels using (15) and $\varepsilon^2(n-r)\le1$ or $\varepsilon^2\mu=1$. The added recorded speed is at most $\sqrt{E_r}$, leaving degree at most $r\le L$ on the recorded tree. The bound for this branch is $C_L(s+\varepsilon)^r p^{1-1/L}$, with $r\ge1$.

Consequently the difference in total variation between the small-component measure and the terminal polynomial is at most
$$
                   C_L\{(s+\varepsilon)^L+
                                  (s+\varepsilon)p^{1-1/L}\}.       \tag{16}
$$
The crucial closure uses the **mass of the terminal polynomial**. It is $1+o(1)$ uniformly in $n,s$, by (8), (13), the bounded coefficients and the zero masses for $r\ge2$. The full grand canonical mass is $1+O(\varepsilon)$, since inserting a label costs an excluded probability at most $(4\pi/3)\varepsilon^3\|\int h\,dw\|_\infty \mathbb E n$ with $\mathbb E n\le\mu$. Canonical mass is one. Taking masses in (16) and the maximum if required yields
$$
             p\le o(1)+C_L(s+\varepsilon)^L+
                              C_L(s+\varepsilon)p^{1-1/L}.
$$
Young's inequality absorbs the last term into $p/2+C'_L(s+\varepsilon)^L$. Restore the omitted mass in (16) and use (13), now with $n=N$ or grand canonical coefficients one. Taking the supremum through $t$ gives (5). At $L=2$ the speed estimate is the square root of the unknown mass, which suffices for a quadratic error. This proof does not continue from an arbitrary positive time, when the exact initial insertion rule is lost.

### Initial renormalized response

For (5a), $S_u h\to h$ in $L^1((1+|w|)\,dy\,dw)$ and its spatial envelope is $H$. Splitting the difference of the two products and integrating the absolute values of gain and loss as in §5 gives $Q(S_u h,S_u h)\to Q(h,h)$ in $L^1$. Use the envelope on the undifferenced factor and the weighted norm on the other factor, exchanging the integration variables in the bound when needed. By strong continuity of $S$, $B_2(s)/s\to Q(h,h)=:Q_0$ in $L^1$. Thus (5) permits replacement of $F_\varepsilon(s)$ by $S_s h+sQ_0$ with iterated error $o(s)$, also after applying the Lipschitz map $\beta$, extended linearly below zero. The resulting difference quotient is
$$
            Q_0\int_0^1\beta'(S_s h+\theta s Q_0)\,d\theta .
$$
Boundedness and continuity of $\beta'$, convergence in measure of $S_s h$ and integrability of $Q_0$ give (5a), for instance by subsequences and dominated convergence. For limits in Theorem C, weak lower semicontinuity first passes (5) to each limit density, so the same argument gives its strong initial response. There is no interchange of the small-time and particle limits.

## 7. All-time compactness under the physical hypotheses

Work in physical coordinates throughout this section. Write $D=N$ or $\mu$ according to ensemble, $M_0=\int f_0$, and $\rho_0=\int f_0\,dv$. Let $\delta_\varepsilon$ be the supremum of $\int_U\rho_0$ over sets of volume at most $(4\pi/3)\varepsilon$. Absolute continuity gives $\delta_\varepsilon=o(1)$. Canonically each insertion ratio is at least $1-\delta_\varepsilon$. Hence $-\log Z_N=o(N)$ and $F_\varepsilon(0)\le f_0/(1-\delta_\varepsilon)$. The positive excess above $f_0$ thus has vanishing integral. Mass one implies strong convergence at zero, also with any fixed integrable weight against $f_0$, by truncating that weight. Grand canonically let $\Xi$ be the partition sum. Then
$$
               \log\Xi=\mu M_0+o(\mu),\qquad F_\varepsilon(0)\le f_0 .
$$
For the lower bound retain just size $\lfloor\mu M_0\rfloor$, use insertion for the normalized datum with union volume $O(\varepsilon)$, and Stirling's formula. The upper bound drops exclusion. The grand canonical marginal is $f_0$ times the probability of no exterior center in its exclusion ball. The probability of a center there is at most $\mu\int_{B_\varepsilon(x)}\rho_0\to0$ at almost every $x$ by differentiation. This gives the same weighted convergence, in particular with $|\log f_0|$ on its positive set. The identical fixed-number insertion argument for several distinguished labels gives initial chaos (in the grand canonical case use factorial correlations). In the canonical case use the upper bound by the product times $(1-\delta_\varepsilon)^{-k}$ and mass one.

The marginal mass is constant in time, energy is conserved and spatial second moments in open space are bounded by twice their initial value plus $2T^2$ times the energy. Let $\gamma$ be a normalized Gaussian proportional to $\exp(-3(|x|^2+|v|^2))$, omitting $|x|^2$ on the torus. Use as reference $R$ the independent product of $N$ copies of $\gamma$, or the Poisson law of intensity $\mu\gamma$ (uniformly ordered within each size). Write $P_t$ for the full law. Relative entropy satisfies
$$
                         \mathcal H(P_t\mid R)\le C_T D.           \tag{17}
$$
In fact volume preservation gives in the canonical case
$$
 D^{-1}\mathcal H(P_t\mid R)=\int F_\varepsilon(0)\log f_0
                    -D^{-1}\log Z_N-\int F_\varepsilon(t)\log\gamma .
$$
For Poisson replace $-D^{-1}\log Z_N$ by $1-\mu^{-1}\log\Xi$. Entropy testing by $\sum_i\phi(z_i)$ gives a lower bound by $D\int F_\varepsilon(t)\log(F_\varepsilon(t)/\gamma)$ canonically, and by
$D\int[F_\varepsilon(t)\log(F_\varepsilon(t)/\gamma)-F_\varepsilon(t)+\gamma]$
for Poisson, by the respective product Laplace formulas and optimization. These imply uniform integrability, tightness and
$$
                    \int F_\varepsilon(t)\log F_\varepsilon(t)
                              \le \int f_0\log f_0+o(1).             \tag{18}
$$
For example the negative part is bounded by a constant times the second moments plus an integrable Gaussian by splitting at $\exp(-1-|x|^2-|v|^2)$. In the torus version omit $|x|^2$. The same lower semicontinuity argument as for (14) passes (18) to weak limits at every time. For the variable-mass Poisson case one can use the nonnormalized reference $e^{-\eta(|x|^2+|v|^2)}$ with the mass correction in the relative entropy and take $\eta\downarrow0$ after the weak limit.

### A collision estimate that counts labels

Let $K_\tau$ count the labels involved in at least one collision over the next $\tau$ units from a configuration, setting it to zero off the regular admissible set. Under $R$, for small $\tau>0$,
$$
 \log\mathbb E_R e^{\lambda K_\tau}
 \le D\sum_{r\ge2} e^{\lambda r} C^r \tau^{r-1},
                   \qquad\lambda=\tfrac14\log(1/\tau).             \tag{19}
$$
Indeed expand the product over nonsingleton components of $1+(e^{\lambda r}-1)$, and bound each selected disjoint family by requiring only isolated connectivity within each member. The empty term is one, including the convention off the admissible set. Independence now applies under the reference. A family of $j$ ordered sizes $r_i$ has combinatorial factor at most $D^{\sum r_i}/(j!\prod r_i!)$ when summing over all size lists. For the Poisson case this uses factorial moments. Each isolated connectivity integral $J_r^\mathrm{conn}$ satisfies
$$
             \frac{D^r}{r!}J_r^\mathrm{conn}\le D C^r\tau^{r-1}.
$$
Use the positive tree estimate of §4 with the fixed physical diameter, $h=\gamma$, no dummy times and no negative edges. The proof uses translations on either space and $D\varepsilon^2=1$. The Gaussian absorbs $e^E$. Summing over $j$ gives (19), whose right side is $O(D\sqrt\tau)$. This argument requires no estimate on the total number of recollisions of an involved label.

The entropy variational inequality and (17) now give
$$
 D^{-1}\mathbb E_{P_t}K_\tau\le C_T/\log(1/\tau),\qquad
 \|F_\varepsilon(t+\tau)-S_\tau F_\varepsilon(t)\|_1
                        \le 2 C_T/\log(1/\tau).                     \tag{20}
$$
The second estimate couples each label with its free endpoint. Only involved labels contribute. This works at any deterministic restart time, because (17) uses the law at that time. No fresh product assumption is made.

### Time topology and velocity averages

For smooth compact tests the free shift error is $O(\tau)$ by the first moment. Thus (20), tightness and uniform integrability give a common subsequence converging uniformly against all fixed $L^\infty$ tests. In detail, diagonalize on a countable uniformly dense family of compact continuous tests on increasing boxes, using scalar Arzelà–Ascoli. At each time weak $L^1$ compactness by uniform integrability and tightness identifies the unique density for these limits. Approximate a bounded measurable test on a large box in measure by uniformly bounded continuous functions and use uniform integrability to control the error uniformly in time and index. Each finite-system path is continuous in this topology by a.s. continuity at deterministic times against continuous tests and the same approximation. By weak lower semicontinuity (20) holds for the limit. Strong continuity of the free group now gives strong continuity of that limit from either side (for the left side apply $S_{-\tau}$ to the estimate ending at the fixed time). At zero the strong trace is $f_0$. Integrating the derivative of spatial tests along continuous center paths and truncating velocities using the energy bound yields
$\partial_t\int f\,dv+\nabla_x\cdot\int vf\,dv=0$ with the initial trace.

For the final assertion let $b$ be Lipschitz with $b(0)=0$, including the identity. The analogue of (20) holds for $b(F_\varepsilon)$ with its Lipschitz constant. First restrict $\psi$ to a fixed velocity ball using the second moment. Partition time into fixed slabs of length at most $\delta$. On each slab replace $b(F_\varepsilon)$ by free streaming from its value at the left endpoint. The $L^1$ error after averaging tends to zero uniformly as $\delta\downarrow0$. Truncate those initial values to bounded magnitude and bounded spatial support at a uniformly small additional cost by uniform integrability and tightness. For fixed cutoffs we thus need only compactness of
$$
                    A(u,x)=\int\psi(v)a(x-uv,v)\,dv
$$
for a bounded set of $L^2$ data supported in a common position and velocity box and $u$ in one fixed slab measured from its start.

For spatial frequency $\xi\ne0$ take the Fourier transform in $x$, split $v$ parallel and perpendicular to $\xi$, apply Cauchy–Schwarz in the bounded perpendicular section, and Plancherel in $u$ on the line. This yields
$$
          \int_{\mathbb R}|\widehat A(u,\xi)|^2du
               \le C|\xi|^{-1}\int|\widehat a(\xi,v)|^2dv.
$$
The same estimate holds for nonzero lattice frequencies. High spatial frequencies are thus uniformly small on the slab. On bounded frequencies the time derivative has a uniform $L^2$ bound on the slab by the bounded multiplier $\xi\cdot v$, and so do spatial derivatives. Compactness on bounded spacetime boxes follows by Rellich and approximation. The original averages have common bounded support in open space for these cutoffs. This gives $L^1$ compactness on each of the finitely many slabs, then globally by uniform approximation. For $b$ the identity, the limits are identified by the weak convergence and velocity truncation. For nonlinear $b$ the corresponding identification is open.

## 8. Quantitative counterexample if only ordinary chaos is required

In this section the positions have extra correlations. The idea of forbidding future hits is known from the grand canonical example in [arXiv:1612.03722, §4](https://arxiv.org/pdf/1612.03722). Here the velocity law can be prescribed exactly even for unbounded speeds. We give the quantitative estimate because an exclusion with a vanishing pair volume can still have order-one effects after summation over partners.

Write $h(v)$ for a probability density, $m=\int |v|h(v)dv$ and $B=1+m$. Use independent velocities with this law. On the event
$$
                  G=\{N^{-1}\sum_i |v_i|\le B\}
$$
order the labels by nonincreasing speed. Ties have probability zero. In that order sample positions successively, each uniformly on the unit torus outside the tubes that would lead to overlap with an earlier freely streaming center at some time of $[0,T_*]$, where $T_*=(32\pi B)^{-1}$. Return the labels to their original names. If $G$ fails use ordinary uniform positions conditioned on initial nonoverlap, independently of velocities given the failure. The rule is symmetric. We work for all sufficiently large $N$.

For earlier index $j<i$ in the speed order the forbidden volume is bounded by the volume of a ball swept along a segment, at most
$$
        a_j=\frac{4\pi}{3}\varepsilon^3+
                       2\pi T_* |v_j|/N.
$$
Projection to the torus can only decrease volume. On $G$, $\sum_j a_j\le (4\pi/3)\varepsilon+1/16\le1/4$ eventually. This is why one can handle arbitrarily large speeds. Each conditional density is at most $4/3$. The fallback joint position density is also at most $(4/3)^N$ by insertion. Translation invariance conditional on all velocities gives an exactly uniform individual position for every velocity vector. Thus the initial first marginal is exactly $h$, and the full relative entropy against the independent product is at most $N\log(4/3)$. Specific ordinary entropy is bounded as well. On $G$ every trajectory is free over the whole interval. By Chebyshev, $\mathbb P(G^c)\le \operatorname{Var}_h(|v|)/N$.

### Quantitative decorrelation of the sequential positions

Fix the velocities in $G$ and use speed indices. Write $d_{\rm TV}$ here for half the total variation norm of probability differences. For two pasts, the distance of the next uniform kernels is at most $\sum_{j<i} c_j {\bf1}_{x_j\ne x'_j}$, where $c_j=2a_j$. Indeed the distance between two uniform laws on sets is one minus their intersection volume divided by the larger volume. One changed coordinate removes at most $a_j$ from that intersection on the larger side, and the available volume is at least $3/4$. This argument works for arbitrary pasts. Also $\sum c_j\le1/2$.

If pasts agree up to index $j-1$ and differ at $j$, couple the future successively by maximal couplings. For $i>j$ the mismatch probability satisfies
$$
 p_i\le c_j+\sum_{j<\ell<i}c_\ell p_\ell
      \le c_j\prod_{j<\ell<i}(1+c_\ell)\le 2c_j .
$$
An explicit maximal coupling uses the common part of the two uniform densities, then their normalized remainders. A union bound therefore controls any future tuple.

For a set $A$ of $l$ selected indices smaller than $i$, let $U_j,V_j$ be the conditional laws of $X_A,X_i$ given the first $j$ positions. These are probability kernels, including point masses for revealed coordinates. The covariance identity
$$
 \mathcal L(X_A,X_i)-\mathcal L(X_A)\otimes\mathcal L(X_i)
   =\sum_{j=1}^i \mathbb E[(U_j-U_{j-1})\otimes(V_j-V_{j-1})]          \tag{21}
$$
follows on rectangles by scalar martingale orthogonality, hence as finite measures. At $j=i$ the first difference is zero. At earlier indices the second difference has total variation norm at most $4c_j$, by comparison of a conditional law with the mixture over the newly revealed coordinate. Likewise the first difference is bounded by $4l c_j$ for $j\notin A$, and by 2 for $j\in A$. Taking norms in (21) gives at most
$$
                 16l\sum_j c_j^2+8\sum_{j\in A}c_j .
$$
Telescope over the chosen $k$ labels in speed order. Since the individual laws are uniform, the error from independent uniform positions is at most
$$
                16 k^2\sum_j c_j^2+8k\sum_{j\text{ chosen}} c_j .    \tag{22}
$$
For fixed original labels integrate over all velocities, restricting the bound to $G$. The expected full square sum there is $O(1/N)$ by the finite second moment, and the expected chosen sum is $O(k/N)$ because each $c_j$ depends only on that label's speed. The initial velocities were sampled independently before sorting. At any time through $T_*$ free translation at fixed velocities preserves the error and the independent uniform reference. The failure event contributes at most twice its probability even when the actual dynamics on it changes velocities. This proves the claimed $O(k^2/N)$ estimate, including chaos for $k=o(\sqrt N)$.

### Detecting the false kinetic limit

Take $h$ proportional to
$$
  (1+|v_1|)^{-4}{\bf1}_{|v_2|,|v_3|<1/8}
       + |v-e_1|^{-2}{\bf1}_{0<|v-e_1|<1/16}.
$$
It has finite energy and entropy, infinite third absolute moment and is unbounded. At incoming velocities $e_1,-e_1$ and normal $(-e_1+e_2)/\sqrt2$, the first outgoing velocity is $e_2$ with strictly positive flux. Nearby incoming sets have positive product measure. A nonnegative smooth velocity test supported near $e_2$ and positive there sees strict gain and zero loss. The stationary limit vanishes in that neighborhood, so the same contradiction holds with $\beta(z)=\log(1+z)$ since $\beta'(0)=1$. The collision operator is in $L^1$ here by homogeneity and finite first moment. This establishes the negative assertion even with exact initial marginal. The additional exclusion of future hits is essential to this construction.

## 9. Boundary of the result

Theorem D rules out a universal affirmative statement under ordinary chaos, even with quantitative convergence of growing marginals. Theorem C supplies a compactness topology and a strong free-transport modulus for limit paths under the full physical assumptions on the two product preparations. It cannot replace incoming collision traces by products. Strong compactness of velocity averages also leaves open oscillations of the density in velocity and the limit of a nonlinear renormalization. Theorem B controls initial orders through a single expansion from time zero. Its constants are not uniform in order, and restarting would require control of correlations. Theorem A obtains actual identification for a class with extra structure in open space. General conditioned products at physical entropy, including general homogeneous finite-energy data at positive times, remain outside that identification argument. No selection theorem or general uniqueness statement is asserted.

The companion verifier tests finite identities, bounds and failure modes. It is not a machine-checked proof of the limiting arguments.
