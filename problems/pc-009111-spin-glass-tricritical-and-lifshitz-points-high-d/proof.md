# A low-temperature field ceiling for both proposed AT special points

**Physics Commons PC-9111 · Partial Result**

## 1. What is bounded

Use the nearest-neighbor Edwards–Anderson model on the actual hypercubic lattice, with $D=2d$. In bond standard deviation units the finite-volume weight is

$$
 \exp\left\{\beta\left(\sum_{ij}J_{ij}\sigma_i\sigma_j+h\sum_i\sigma_i\right)\right\},
 \qquad \sigma_i=\pm1 .
$$

Each unoriented edge occurs once. Write $E(A)$ for the edges with both endpoints in $A$. Assume an iid symmetric bond law of variance one, fixed as dimension varies. For bond standard deviation $s>0$, substitute $h=h_{\rm phys}/s$ and $\beta=s/T_{\rm phys}$ with Boltzmann constant one. Only integer dimensions enter the proof. All logarithms are natural.

The result excludes an **open portion of the cold, high-field region** from both proposed scenarios of ordering. In particular it bounds where either point could run into zero temperature. It gives no lower bound on the field of a transition.

**Theorem.** Each of the following sufficient conditions gives conclusions (i)–(iii) below.

* **Fourth moment.** Let $M=\mathbb E J^4<\infty$, $R=2\sqrt M$, $C=64+2\log R$. For all sufficiently large $D$ set
  $$
   L=\log D+C,\qquad H=\sqrt{DL}.
  $$
  The region is $h\ge H,\ \beta\ge H/D$.
* **Weaker moments.** Fix $2\le p<4$ with $\mathbb E|J|^p<\infty$. For every fixed $a>0$ and all sufficiently large $D$, use $H=aD^{2/p}$. The region is $h\ge H,\ \beta\ge4\log D/H$. This includes the finite-variance case.
* **Every dimension and temperature.** For variance one alone, $h\ge8192D$ suffices uniformly over all $\beta>0$. This coarse bound is included to give a finite ceiling even outside the cold region.
* **Explicit finite dimensions.** For a standard normal bond (G) or a fair sign (S), each row gives a region $h\ge H,\ \beta\ge b/2$. The last column is an auxiliary probability.

|Law|d|H|b|u|
|---|---:|---:|---:|---:|
|G|7|12.3|0.572|0.130|
|G|8|13.4|0.542|0.118|
|G|9|14.4|0.516|0.108|
|S|7|11.2|0.768|0.139|
|S|8|12.3|0.701|0.126|
|S|9|13.4|0.649|0.115|

Here are precise meanings of the exclusions. Constants in decay bounds may depend on the dimension, law and chosen region, uniformly over $h,\beta$ in that region.

1. **Local stability.** Two finite systems sharing the iid model in a ball of radius $r$ about $x$ have disorder-averaged absolute difference of central magnetizations at most $A e^{-cr}$, $c>0$. Outside one may use different volumes, free, periodic or fixed spin boundaries, with external data independent of the interior bonds. Section 3 specifies the comparison. There is also a local observable version. Consequently the bulk limit selected by these boundaries is the same in mean absolute difference.
2. **Susceptibility.** On finite free boxes and tori (side at least five), writing $m_i=\langle\sigma_i\rangle$ and $G_{ij}=\langle\sigma_i\sigma_j\rangle-m_i m_j$, one has
   $$
    \mathbb E |G_{ij}|\le A e^{-c\,\mathrm{dist}(i,j)},\qquad
    \sup_i\sum_j\mathbb E G_{ij}^2<\infty
   $$
   uniformly in volume. The bulk limits satisfy the same estimates.
3. **Overlap.** In growing cubes with free or periodic boundary, two independent Gibbs replicas at common disorder have $Q=|V|^{-1}\sum_i\sigma_i\tau_i$ converging in joint mean square to a deterministic $q(\beta,h)$, continuous at positive temperature throughout the region. The limiting overlap distribution is a single atom. The bounds also apply to finite-volume zero-temperature Gibbs limits at fixed field. For atomless bonds $q\to1$ continuously at $T=0$ in the region. Atomic bonds can have local degeneracies and we do not claim joint continuity there.

In units with bond variance $1/D$, the fourth-moment result reads
$$
 h_{\rm phys}^2\ge \log D+C,\qquad T_{\rm phys}\le1/\sqrt{\log D+C}.
$$
In particular any accumulation field at zero temperature of an AT line or of either specified ordering boundary, for fixed large dimension, must have square at most $\log(2d)+C$ in these units. With variance-one bonds this says $h^2\le D(\log D+C)$. With only a finite $p$-moment as in the second case the corresponding bound is $h=o(D^{2/p})$ as $D\to\infty$ for such fields, in variance-one units. All such statements concern equilibrium ordering detected as specified above. Equality at a ceiling is left possible.

For context, [the posing paper, p. 13](https://arxiv.org/pdf/1909.03284#page=13) asks whether the two points survive. The [large-connectivity cavity calculation, Appendix A, Eq. (A12)](https://arxiv.org/pdf/1401.1729#page=14) predicts the logarithmic squared-field scale with unit leading coefficient in normalized units. The theorem supplies a **one-sided lattice bound** with that coefficient and bounded additive slack. The cavity approximation is not an assumption. There is no inference of equality or even existence of a line. The proof uses a two-replica bond expansion related to the [blue bonds in spin-glass percolation](https://arxiv.org/abs/0707.0073). We derive everything needed from the finite Gibbs weights. External mathematical facts used below are elementary probability, calculus, finite graph theory, completeness of $L^2$, and the usual elementary inequalities and convergence theorems for expectations.

## 2. A cluster estimate with adjustable costs at individual sites

Consider two independent draws conditional on the same disorder in a common region. Outside it the two Gibbs systems may differ. On common sites call $i$ a disagreement if $\sigma_i=-\tau_i$. Sample auxiliary edges on the common graph, independently given the spins. Only edges between disagreements can open. An isolated disagreement counts as a component. There write $s_i=\sigma_i$. The joint Boltzmann factor on this edge is
$$
 e^{2\beta J s_i s_j}=e^{-2\beta |J|}
 +{\bf1}_{J s_i s_j>0}(e^{2\beta|J|}-e^{-2\beta|J|}).
$$
The first weight is closed and the second open. The probability of opening is at most $\min(1,4\beta|J|)$. Edges from disagreements to agreements have joint factor one. A connected open component of disagreements can be swapped between replicas with no weight change if all incident edges are in the common region. In this statement closed edges between disagreements carry their closed weight.

Fix a connected set $A$ of $n$ sites containing a root $x$, with all incident edges in the common graph. Fix a pattern $s\in\{\pm1\}^A$ of disagreements, a subset $W\subseteq A$, and a finite cutoff $K>0$. Consider the event that
* the pattern holds and $A$ is internally open-connected,
* an open edge leaving $A$ must start in $W$ and have $|J|\le K$.

For $W=\varnothing$ this specifies a whole component. Write $k_i$ for the internal degree at $i$. An upper bound for the conditional probability of internal connectivity is
$$
 P_* = \prod_{i\in A\setminus\{x\}}
 \min\left(1,4\beta\sum_{j\in A:j\sim i}|J_{ij}|\right).                      \tag{1}
$$
Indeed in a tree towards $x$, every nonroot has a parent. Retain just the parent choices at vertices whose displayed factors are below one. In any valid such choice the selected edges are distinct. Use independence for these choices and then enlarge the sum of products to all choices. One can also use $P_*=1$.

Remove $A$ and all incident edges from both systems. Let $Z_0$ be the joint exterior partition function and use the resulting product law to define
$$
 m_y^+=\tfrac12\langle\sigma_y+\tau_y\rangle_0,\qquad
 F_i=h+\sum_{y\notin A:y\sim i}m_y^+ J_{iy}.
$$
All coefficients are bounded by one and independent of the removed bonds. Conditional on the exterior disorder the random sums at distinct sites of $A$ are independent, even when their exterior neighbors overlap.

Summing the internal auxiliary edge weights subject to connectivity costs at most the original internal spin weight times $P_*$. The unnormalized event weight is therefore at most
$$
 P_* Z_0\exp\left(2\beta\left[\sum_{ij\in E(A)}J_{ij}s_i s_j+KD|W|\right]\right).
$$
Indeed each prohibited opening gives boundary factor at most one. Each allowed exception costs at most $e^{2\beta K}$. For the full denominator, choose any $S\subseteq A$. On $S$ put both replicas equal to $a_i=\mathrm{sign}(F_i)$ (either sign at zero). Keep the other sites opposite with patterns $s_i,-s_i$, allowing a *global* swap of this remaining part. One of the two choices has nonnegative mean exterior interaction for the opposite part because the swap reverses that mean. The internal energies are unchanged by this choice. Jensen's inequality on the exterior then lower bounds the denominator by
$$
 Z_0\exp\left(2\beta\left[\sum_{i\in S}|F_i|
  +\sum_{ij\in E(S)}J_{ij}a_i a_j
  +\sum_{ij\in E(A\setminus S)}J_{ij}s_i s_j\right]\right).
$$
This step accommodates different exterior Gibbs systems.

Let $0\le t_i\le b\le 2\beta$. Take the event probability bound from this ratio with $S=\{i:t_i\ge v\}$ for $0<v\le b$, with logarithmic weight $dv/(2\beta)$. Use the trivial bound $P_*$ for the remaining weight. Each bound is an upper bound on the same probability, so their weighted geometric mean is also an upper bound. The measure of levels including at least one endpoint is $\max(t_i,t_j)$ and that including both is $\min(t_i,t_j)$. We obtain
$$
 P_J(\text{event})\le P_*\exp\left(
 bKD|W|-\sum_i t_i|F_i|+\sum_{ij\in E(A)}c_{ij}J_{ij}\right),\qquad
 c_{ij}=\max(t_i,t_j)s_i s_j-\min(t_i,t_j)a_i a_j.                   \tag{2}
$$
In particular $|c_{ij}|\le t_i+t_j$. If a factor in (1) vanishes the event is impossible.

For the asymptotic estimates let $b=1$ when $2\beta\ge1$ and $b=2\beta$ otherwise. The $t_i$ will only use the external bonds at $i$, exterior data and incident internal **magnitudes**. Put
$$
 S_i=\sum_{j\in A:j\sim i}J_{ij}^2,\quad U_i=\sum_{j\in A:j\sim i}|J_{ij}|.
$$
Average (2) over the internal signs. The coefficients $c_{ij}$ are fixed under this averaging. Use $\cosh z\le e^{z^2/2}$ and $c_{ij}^2/2\le t_i^2+t_j^2$ and then average the external bonds at each site. This gives the bound
$$
 e^{KD|W|}\,\mathbb E_{\rm int}\prod_{i\in A} f_i,\qquad
 f_i=g_i\,\mathbb E_{\partial i}\exp\{-t_i|F_i|+t_i^2 S_i\}.        \tag{3}
$$
Here $g_x=1$, and otherwise $g_i=\min(1,4\beta U_i)$ or one when using the trivial bound. The boundary expectation conditions on the exterior and internal magnitudes. By Cauchy–Schwarz between the two sublattices, the last expectation of the product is at most $\prod_i\|f_i\|_2$, with norms over internal magnitudes. The edge sets incident to sites of one color are disjoint. Section 3 gives the version for general graphs.

## 3. From finite sets to local stability

We first give the implication needed of (2) or (3). The local comparisons use embedded lattice balls with their nearest-neighbor edges, possibly intersected with a free box. Both systems have identical graph, field, inverse temperature and bond realizations inside the comparison ball. All edges incident to a site strictly inside the radius are included and no other interaction touches these inner sites. All common bonds are iid, independent of whatever extra interactions, spin constraints or exterior disorder are used beyond the inner sites. More precisely the extras may act on the outer shell and beyond, independently of the common bonds. Arbitrary dependence between the two exteriors is allowed for disorder. Conditional on all parameters the replicas are independent. This includes a small free ball compared with a large torus sharing its bonds. A fixed exterior spin boundary can be placed outside the ball. We do not maximize over boundary data after observing the interior disorder.

Suppose there are deterministic weights $w(A)$ for connected rooted sets, constants $B<\infty$ and $0<\rho<1$, with
$$
 \sum_{A\ni x,\ |A|=n}w(A)\le B\rho^n,\qquad
 \mathbb E P_J(\text{event of Section 2 summed over patterns})
       \le e^{KD|W|} w(A).                                         \tag{4}
$$
Only sets within the inner sites are needed. We show that the averaged probability of an open path of disagreements from $x$ to distance $r$ decays exponentially in $r$, with paths stopped upon first reaching the outer shell.

Choose $K$ so large that $2D\sqrt{\mathbb P(|J|>K)}<1/2$. Call edges above the cutoff heavy. The probability of any simple path from $x$ of length $m\ge r$ inside the ball having at least half its edges heavy is at most $\sum_{m\ge r}2^{-m}$, by independence, a subset bound and at most $D^m$ choices. On its complement give open edges cost zero if heavy, one otherwise. Any open path to the shell costs at least $r/2$, by erasing loops. On a crossing, the sets $A_j$ reachable from $x$ at cost at most $j$, for integers $r/4\le j\le r/3+1$, are interior for large $r$. They have size at least $j+1$ by a least-cost path to the shell and at most $(2r+1)^d$. They are internally open-connected. For any fixed $\eta>0$, some consecutive pair satisfies
$$
 |A_{j+1}\setminus A_j|\le(\eta/D)|A_j|.
$$
Otherwise growth by a fixed factor for order $r$ steps contradicts the polynomial bound at fixed dimension. All outgoing open edges of $A_j$ are light and end in the added set. Their inside endpoints give a set $W$ of size at most $\eta |A_j|$.

Take $0<\eta<1/2$ so small that $\rho\exp(KD\eta+\mathcal H(\eta))<1$, where $\mathcal H(t)=-t\log t-(1-t)\log(1-t)$. At most $\exp(n\mathcal H(\eta))$ subsets qualify, by summing their Bernoulli-$\eta$ probabilities. A union bound in (4) for $n\ge r/4$ gives the desired exponential decay. This argument needs no independence between the cut and the spins.

Swapping the central component when it misses the shell cancels $\sigma_x-\tau_x$ in the joint expectation. Thus the absolute difference of magnetizations is at most twice the conditional crossing probability. For an observable supported on several sites swap the union of the components meeting the support if all miss the shell. This exchanges its two values and bounds the difference by twice its sup norm times the sum of crossing probabilities from its support. For two copies of the same system use
$$
 2G_{xy}=\langle(\sigma_x-\tau_x)(\sigma_y-\tau_y)\rangle.
$$
Taking the shell strictly before $y$ gives cancellation in the same way. One can take radius proportional to the distance on free boxes. On equal-side tori truncate the radius also at a quarter side length, still proportional up to a dimension-dependent factor. Polynomial volume growth proves absolute summability and $G_{xy}^2\le |G_{xy}|$. Here and below boxes and tori used for the thermodynamic limit can be taken cubic.

For a rectangular torus of arbitrary aspect ratio use (4) directly on the full graph with $W=\varnothing$, provided (4) holds there. The bipartite product inequality in (3) extends to all simple graphs, by integrating one independent edge variable at a time, applying Cauchy–Schwarz to its two endpoint factors and replacing each by its conditional quadratic norm. Iterate until the full norms result. Thus the estimates below apply on the full torus too. Swapping a whole open component not containing $y$ gives the bound by twice the probability of a component of size at least $\mathrm{dist}(x,y)+1$. The same argument applies on free boxes.

For a common infinite iid environment, local averages in expanding free balls are Cauchy in mean absolute difference and hence in $L^2$ by boundedness. Their limits give consistent local probabilities (use the countable family of cylinder events and the finite consistency identities). Summable errors also give almost sure convergence for nested balls of successive integer radii. Other specified bulk approximations agree by the comparison. Passing finite-distance bounds to the limit proves the bulk correlation claim.

Write $N=|V|$. Conditional thermal variance of $Q$ has expectation at most $2N^{-2}\sum_{ij}\mathbb E|G_{ij}|=O(1/N)$, by factoring the difference of the squares of $\langle\sigma_i\sigma_j\rangle$ and $m_i m_j$. The conditional mean is $N^{-1}\sum_i m_i^2$. Replace each interior term by the squared magnetization in its free ball of fixed radius $r$. The expected absolute error in the average is at most $2A e^{-cr}$ plus a vanishing boundary fraction. The replacements are bounded and independent beyond distance $2r+1$, so their mean has variance $O_r(1/N)$. Sending the side length and then $r$ to infinity proves joint mean-square concentration, with
$$
 q(\beta,h)=\lim_{r\to\infty}\mathbb E\,m_{x,\mathrm{free\ ball}(r)}^2.
$$
The approximation is uniform on each claimed region. At positive temperature each term is continuous by dominated convergence. All finite-volume bounds persist on taking $\beta\to\infty$ at fixed $h$, which selects the uniform ground-state law. For atomless bonds a full lattice free ball at a specified positive field has an almost surely unique ground state. Configurations with different edge products cannot tie with positive probability. Identical products imply a global flip, which could tie only at zero total magnetization. The ball has odd cardinality by inversion about its center, so this is impossible. Thus at fixed positive field and zero temperature each term equals one. For joint continuity at a specified such field use the almost surely positive finite-volume energy gap at that field, dominated convergence and the uniform approximation.

## 4. Explicit bounds for small integer dimensions above six

Write $m(t)=\mathbb E e^{tJ}$, here $e^{t^2/2}$ or $\cosh t$. In deriving (2) use $S=A$ with both spins fixed to plus, giving $F_i$ in place of $|F_i|$, $a_i=1$ and all $t_i=b$. Use $P_*=1$. Averaging external edges costs at most $m(b)^{D-k_i}$ at each site by symmetry and monotonicity. Each internal edge with opposite pattern signs costs $z=m(2b)$, with other edges costing one.

The sum over patterns is bounded by
$$
 2^n\prod_i\left(\frac{1+z^{k_i}}2\right)^{1/2}.                      \tag{5}
$$
Average independent fair pattern signs in any vertex order. With $j$ remaining neighbors a vertex contributes at most $(1+z^j)/2$ since $z^\ell+z^{j-\ell}\le1+z^j$. By convexity of $\log((1+z^j)/2)$ this is at most $((1+z^{k_i})/2)^{j/k_i}$ for $k_i>0$. Reverse the order and take the geometric mean to get (5). Isolated vertices cost one in the average.

Let $u$ be as in the theorem. The verifier checks
$$
 2 e^{-bH} m(b)^{D-k}\left(\frac{1+m(2b)^k}2\right)^{1/2}
 < \tfrac{19}{20}\,u(1-u)^{D-k}\qquad(0\le k\le D).                 \tag{6}
$$
Log convexity makes the endpoints sufficient. All integer degrees are checked. Thus in (4) use
$$
 w(A)=(19/20)^n u^n (1-u)^{\sum_i(D-k_i)}.
$$
Indeed $b<1$ and the number of distinct external neighbors is at most the exponent of $1-u$. Hence the last two factors are bounded by the probability that the root has occupied component exactly $A$ in independent site percolation of density $u$. These events are disjoint. This establishes (4) with $B=1,\rho=19/20$.

## 5. Counting dense sets for the large-dimension bound

A crude count by walks can lose the leading coefficient in the field. Instead, for any simple graph of maximum degree $D$,
$$
 \sum_{A\ni x,\ |A|=n,\ A\ {\rm connected}}\prod_{i\in A}(1+k_i)\le(64D)^n. \tag{7}
$$
To see this, order a fixed set uniformly at random. At each vertex choose one earlier neighbor if possible, independently given the order. All choices give distinct unoriented forests for that order, since the edge orientations are recoverable and the latest vertex of an undirected cycle would need two earlier choices. If $j$ is the number of earlier neighbors, it is uniform from zero to $k_i$. The mean log number of choices at that vertex is $\log(k_i!)/(k_i+1)$, at least $\log(k_i+1)-2$. For example integrate $\log t$ from $1$ to $k_i+1$, subtract $\log(k_i+1)$ and use $\log v\le v$. Some order thus gives at least $e^{-2n}\prod_i(1+k_i)$ forests. Every forest extends to a spanning tree, and each tree has at most $2^{n-1}$ subforests. The number of embedded rooted trees over all such $A$ is at most $4^{n-1}D^{n-1}$, by recording a plane depth-first traversal with two symbols per edge and one neighbor index per descent. Use $e^2<8$ to conclude (7).

It will suffice to prove, uniformly in exterior data, with $\delta=1/1024$,
$$
 \|f_i\|_2\le \delta (k_i+1)/D\quad(i\ne x),\qquad \|f_x\|_2\le 1.      \tag{8}
$$
We may always take $t_x=0$. Indeed (3) summed over $2^n$ patterns then gives (4) with $B=D/\delta$, $\rho=128\delta=1/8$, using the weights
$w(A)=(D/\delta)(2\delta/D)^n\prod_i(1+k_i)$.

## 6. Finite fourth moment

Use $L,H,R,C,M$ from the theorem, $\lambda=H/D$. All estimates are for sufficiently large $D$, independently of the degree at a site. Write $k=k_i,\ S=S_i,\ U=U_i$, and condition on the exterior. Write $F=h+X$ with
$X=\sum_{\ell} a_\ell J_\ell$, at most $D$ independent boundary bonds and $|a_\ell|\le1$. Set $v=\sum a_\ell^2$. Here $a_\ell$ denotes an exterior coefficient and is unrelated to the sign used in (2). With the empty maximum taken to be zero, on failure of $E=\{\max_{\ell}|J_\ell|\le H/8\}$ use $t_i=0$. This adds at most
$$
 p_0=8^4 M D/H^4=8^4 M/(D L^2)
$$
to $f_i$.

### 6.1. A tilted interval estimate, including discrete laws

For $0\le z\le2\lambda$, symmetry, Taylor's formula through degree three and $1+y\le e^y$ give
$$
 Z(z)=\mathbb E[{\bf1}_E e^{-zX}]
 \le\exp\{z^2v/2+D(2\lambda)^4 M e^{L/4}/24\}
 \le \exp(z^2 v/2+1).                                             \tag{9}
$$
The error tends to zero since $L=\log D+C$.

If $v\ge D/2$, under the law tilted by ${\bf1}_E e^{-\lambda X}/Z(\lambda)$, every interval of length one has mass at most $256 R/\sqrt D$ for $X$. Here are details to keep the bound independent of any density assumption. The tilted bonds are independent. Take $D$ large enough that $H/8\ge R$. On $|J|\le R$ their individual laws dominate one quarter of the original measure restricted there, by (9)'s one-bond estimate (normalizer at most two for large $D$) and $e^{-\lambda R}\ge1/2$. In the original law both the restricted mass and restricted second moment are at least $3/4$, by variance one and $R^2=4M$. The restricted first moment is zero. For two independent copies the integral of $(J-J')^2$ over this restriction on both copies is at least $2(3/4)^2$ before tilting. Thus for $|u|\le1/(2R)$, the squared modulus of a tilted characteristic function of $a_\ell J_\ell$ is at most $1-u^2a_\ell^2/64$, using $1-\cos y\ge y^2/4$ for $|y|\le1$. The product characteristic function has modulus at most $\exp(-Du^2/256)$ there.

For a unit interval centered at $w$, majorize its indicator by
$4[\sin((X-w)/(4R))/((X-w)/(4R))]^2$, with the continuous convention at zero. The squared sinc is the characteristic function at $X-w$ of a sum of two independent uniforms on $[-1/(4R),1/(4R)]$. The density is supported within the frequency range just used and bounded by $2R$. Integrating gives at most $8R\sqrt{256\pi/D}<256R/\sqrt D$, as claimed.

Consequently for $2\lambda\le t\le1$,
$$
 \mathbb E[{\bf1}_E e^{-t|F|}]
 \le
 \begin{cases}
 e^{1-L},&v<D/2,\\
 e^{1-L/2}\,2048 R/(t\sqrt D),&v\ge D/2 .
 \end{cases}                                                      \tag{10}
$$
In the first case use $e^{-t|F|}\le e^{-2\lambda F}$ and (9). In the second, factor out $e^{-\lambda h}Z(\lambda)$ and bound the remaining tilted integrand by $e^{-t|F|/2}$. Sum unit intervals on both sides of zero, using $1-e^{-t/2}\ge t/4$. This extra interval factor is what allows the coefficient one in $H^2/(D\log D)$.

### 6.2. Internal bonds and the temperature window

For nonroot vertices use (1). On $E$ when $S\le D/(4L)$ choose
$t_i=\min(1,2\beta,1/\sqrt S)$, omitting the last term at zero. Then $t_i\ge2\lambda$, $t_i^2 S\le1$. Moreover
$$
 g_i/t_i\le 1+\sqrt S+2U
$$
by the parent factor. With (10) this part of $f_i$ is bounded by
$$
 D^{-1}\left[e^{2-C}+2048 e^2 R e^{-C/2}(1+\sqrt S+2U)\right].       \tag{11}
$$
This cancellation of $1/\beta$ is important when $\beta$ tends to zero with dimension.

On $E$ when $S>D/(4L)$, take $t_i=H/[2(D+S)]$, at most $\lambda/2$. Bound by $e^{-t_i F}$ in (3), then use (9). The contribution is at most
$$
 \exp\{1-H^2/[4(D+S)]\}\le 1024 S/H^2.                             \tag{12}
$$
Indeed for $S\le D$ use $e^{-y}\le1/y^2$ for $y>0$ and $D^2<4H^2 S$. For $S>D$ use $e^{-y}\le1/y$.

Since $\|\sqrt S\|_2=\sqrt k,\ \|U\|_2\le k,\ \|S\|_2\le k\sqrt M$, (11), (12) and the bad-boundary term give
$$
 \frac{D\|f_i\|_2}{1+k}
 \le \frac{8^4M}{L^2}+e^{2-C}+2^{17} R e^{-C/2}+\frac{1024\sqrt M}{L}.
$$
The constant terms sum to less than $\delta/2$ by the choice of $C$, and the others go to zero. This proves (8).

## 7. The finite-variance extension

Fix $2\le p<4$, and now $H=aD^{2/p}$ as in Section 1. Use $g_i=1$ and for nonroot sites $t_i=\min(2\beta,1/\sqrt{1+S})$. We first show
$$
 \mathbb P(X<-H/2)=o(1/D)                                         \tag{13}
$$
uniformly in the exterior coefficients. Set $\epsilon=(4/p-1)/12>0$. The probability that any boundary magnitude exceeds $\epsilon H$ is at most $D\,o(H^{-p})=o(D^{-1})$, since the $p$th moment is finite. On the complementary restriction use the exponential moment at $z=6\log D/H$, with symmetric truncation and the order-one Taylor expansion. The unnormalized truncated expectation of $e^{-zX}$ is at most
$\exp(D z^2 e^{z\epsilon H}/2)=\exp(o(1))$, since $1-4/p+6\epsilon<0$. The exponential tail bound adds $D^{-3}\exp(o(1))$, proving (13).

By (3), $t_i^2 S\le1$, and the temperature restriction,
$$
 f_i\le e\left[o(1/D)+D^{-4}+
           \exp\{-H/(2\sqrt{1+S})\}\right].
$$
The two exponentials implicit in this bound come from using $F\ge H/2$ outside (13) and bounding the maximum of $e^{-\beta H}$ and $\exp(-H/(2\sqrt{1+S}))$ by their sum. For every fixed $k$, $H^p\mathbb E\exp\{-H/\sqrt{1+S}\}\to0$ by dominated convergence, dominated by $c_p(1+S)^{p/2}$ with $c_p=\sup_{y\ge0}y^p e^{-y}<\infty$. For all $k$ this dominating expectation is at most $c_p(1+k)^{p/2}\max(1,\mathbb E|J|^p)$ by convexity. Thus after taking square roots and multiplying by $D/(1+k)$, the exponential term goes to zero uniformly. Indeed it is bounded by a fixed multiple of $(1+k)^{p/4-1}$ for large $k$, and converges separately for the finitely many smaller degrees. This proves (8) in the weaker-moment region.

For the all-temperature statement retain this $t_i$ but restore $g_i=\min(1,4\beta U)$. Use Chebyshev's bound $4D/h^2$ for $\mathbb P(X<-h/2)$. On the complementary event, $e^{-t_i|F|}\le e^{-\beta h}+\exp(-h/(2\sqrt{1+S}))$. Using $y e^{-y}\le 1/e$ and $t_i^2 S\le1$ gives
$$
 f_i\le 4eD/h^2+4U/h+2\sqrt{1+S}/h.
$$
It follows that $D\|f_i\|_2/(1+k)\le 4e D^2/h^2+6D/h<1/1024$ for $h\ge8192D$. This proves the last required case of (8).

## 8. Scope of the conclusion and checks

A continuous AT instability with divergent spin-glass susceptibility cannot occur inside these regions. In the equilibrium interpretation of the question, both the full and one-step broken phases require a nontrivial distribution of the spin overlap in the ordered region. At a quasi-first-order onset, a new plateau might initially have zero probability, so concentration exactly at a putative transition would not by itself decide the issue. Here there is concentration throughout an open neighborhood of each interior point, with a continuous single overlap there. This rules out an adjacent equilibrium broken phase of the specified kind even without invoking a diverging length. These implications use the equilibrium overlap criterion. They leave open the behavior of other stationary points of a replica action. No assertion is made about dynamics, disorder-adapted choices of boundary spins or uniqueness among all infinite-volume Gibbs states.

The remaining gap is on the low-field side of the ceilings. Neither the existence of an AT line there nor the signs of the cubic and quartic combinations distinguishing its possible continuations have been established. In particular there is no determination of a threshold dimension for either special point and no proof of persistence above eight. The large-$D$ estimates are asymptotic and do not supply the numerical table. Section 4 supplies that table independently.

The only numerical inequalities needed for the table are (6). The verifier squares them and uses rational intervals for exponentials. For $0\le x\le16$ the degree-100 Taylor sum is a lower bound and the tail is bounded by its first omitted term divided by $1-x/102$. Directed rounding to a rational grid preserves the enclosures. The program also checks finite examples of the graphical expansion, component swap, parent bound, interpolation, pattern sum and forest count, and some scalar estimates. It does not certify the infinite-volume or asymptotic deductions mechanically.
