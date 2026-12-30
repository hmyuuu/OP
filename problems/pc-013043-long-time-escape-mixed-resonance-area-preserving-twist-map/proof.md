# Escape from a resonance with correlated crossings

**Physics Commons PC-13043 · Partial Result**

## 1. Claims and scope

There are two results. The first applies to the map in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013043/) with any measurable choice of layers, including layers selected by broken invariant curves. The second supplies unconditional estimates at arbitrarily long times for one explicit analytic plane twist map.

* **Theorem A** gives an exact decomposition of the lower logarithmic exponent into a term from all slow layers and a term from additional cuts through the faster layers. Under two-sided scaling of the slow-layer flux it gives a necessary and sufficient one-step flux inequality for that flux to predict the survival curve to subpower accuracy. This transfers even nonconvergence. A separate sufficient test uses moments of the duration and the multiplicity of visits. An example shows how changing just their coupling defeats an inference from the layer data.
* **Theorem B** constructs a homoclinic resonance with an elliptic island and a transverse tangle. The incoming-lobe probability of at least one uninterrupted visit of length $n$ or more to a specified parabolic neighborhood is $\asymp n^{-14/5}$. The areas and one-way fluxes of a nested family there, **restricted to the exterior-accessible part**, scale as $s^{9/2}$ and $s^7$. In particular the full survival exponent has limsup at most $14/5$. The proof transports a positive-width family of long paths all the way back to the lobe.

Here $u\asymp v$ means positive upper and lower constant bounds for $u/v$ at the stated limit. All fluxes are one-way areas per iterate. Null sets can be discarded. No stochastic model or decorrelation hypothesis is used. The parabolic region in Theorem B is a separate source of trapping. We do not establish a hierarchy of accessible cantori for that example or resolve the exponent for the full mixed layer.

## 2. A variational identity for the deterministic map

Assume $f$ is invertible, bimeasurable and area preserving, $0<|R|<\infty$, and $I=R\setminus fR$ has area $L>0$. Write $\mu=|\cdot|/L$, $\nu=\mu|_I$, $T(z)=\min\{k\ge1:f^k z\notin R\}$ on $I$, and $S(n)=\nu(T>n)$. Define $X\subset R$ by finite backward exit time. For measurable $U$ of finite area put
$$
 \Phi(U)=\mu(U\setminus fU)=\mu(U\setminus f^{-1}U).
$$
The equality follows by invariance. We use the convention that an empty minimum is infinite. In particular $\Phi(X)=1$ modulo the null sets below.

The levels $f^i\{z\in I:T(z)>i\}$, $i\ge0$, are disjoint by the most recent entry and fill $X$. Hence $\int_I T\,d\nu=\mu(X)<\infty$. Almost all these excursions are finite. The complement $K=R\setminus X$ satisfies $f^{-1}K\subset K$ and is invariant modulo zero by finiteness. These are the transit-time towers underlying the [average exit time identity, §3](https://arxiv.org/abs/math/9604236). For a set $C\subset X$, its area is therefore the expected total number of iterates spent in $C$ before exit. Its flux is the expected number of **maximal contiguous visits** to $C$, counting a visit at time zero. This follows by counting levels in $C\setminus fC$.

For any finite-area domain $D$ define the one-step optimization
$$
 \mathcal{D}_D(t)=\sup_{U\subset D}\{\mu(U)-t\Phi(U)\},\qquad t\ge0. \tag{1}
$$
The supremum is over measurable sets, including the empty set. If $D\subset X$, decompose each $R$-excursion into maximal runs in $D$, of lengths $\ell$. Then
$$
 \mathcal{D}_D(t)=\int_I\sum_{\rm runs}(\ell-t)_+\,d\nu,\qquad
 \mathcal{D}_X(n)=\sum_{m\ge n} S(m). \tag{2}
$$
Indeed a selection of positions in a run has profit equal to the number selected minus $t$ per selected string. Its maximum is realized by selecting the entire run if $\ell>t$ and nothing otherwise. This is measurable by the two exit times from $D$. For $R$ add $\mu(K)$ to the answer for $X$, since the invariant part costs zero and gives its full area. In particular
$$
 S(n)=\mathcal{D}_R(n)-\mathcal{D}_R(n+1). \tag{3}
$$
This difference cancels even a positive-area sea of inaccessible components. The optimizer may have very complicated boundaries.

There is also an upper certificate. With $u=0$ off $D$,
$$
 \mathcal{D}_D(t)=\inf_{0\le u\le t}\int_D[1-u(x)+u(fx)]_+\,d\mu(x). \tag{4}
$$
Indeed, restricting the integral to $U$ and dropping the positive part gives at least $\mu(U)-t\Phi(U)$ by cancellation on $U\cap fU$. For equality take $u(x)$ to be the smaller of $t$ and the forward exit time from $D$, with value $t$ at infinity inside $D$. On each finite run the sum equals $(\ell-t)_+$ by telescoping, since the expression in brackets is nonnegative. On the invariant part it is 1. The same tower argument applied to $D$ proves (4) also for arbitrary $D$ of finite area.

For example, refine a partition of $D$ into cells $B_i$ and include $B_0=D^c$ with $u_0=0$. Choosing any cell constants $0\le u_i\le t$ gives the upper bound
$$
 \sum_{i\ne0,j}\mu(B_i\cap f^{-1}B_j)[1-u_i+u_j]_+ .
$$
Unions of cells in (1) give lower bounds. Both converge to the optimum under optimization along nested generating grids, for each fixed $t$. Indeed finite unions approximate measurable subsets in area and bounded step functions approximate bounded measurable functions in $L^1(D)$ by ordinary regularity of finite area measure. Changing a cut by area $\eta$ in normalized symmetric difference costs at most $(1+2t)\eta$, and changing $u$ in $L^1$ by $\eta$ costs at most $2\eta$. On unbounded domains include a shrinking remainder in measure. Thus only **one-step** transition areas are needed at each refinement. There is no uniform-in-time assertion about a fixed mesh.

## 3. Which layer fluxes control the exponent?

Partition $X$ modulo zero into countably many positive-area cells $C_v$. These may be obtained by cutting along partial barriers and removing inaccessible components. Define
$$
 A_v=\mu(C_v),\quad \phi_v=\Phi(C_v),\quad
 \tau_v=A_v/\phi_v,\qquad H(t)=\sum_{\tau_v\ge t}\phi_v .
$$
By the visit interpretation, $0<\phi_v\le A_v$, $\sum_v A_v=\mu(X)$. The clock $\tau_v$ is the mean duration of a contiguous visit under its own incoming area. In a tree of layers $\phi_v$ includes **all** one-step entrances, including those from descendants. If jumps skip layers they too must be counted. Let
$$
 B_t=\bigcup_{\tau_v\ge t} C_v,\qquad F_t=X\setminus B_t,\qquad
 E(t)=\mathcal{D}_{F_t}(t).
$$
Thus $E$ tests for additional small-flux subsets inside the nominally faster part. In (1) its flux is measured against the entire complement, including $B_t$.

**Theorem A.** Put $\alpha(g)=\liminf_{n\to\infty}[-\log g(n)]/\log n$, with $-\log0=+\infty$. Then for every such partition
$$
 \boxed{\alpha(S)=\min\{\alpha(H),\ 1+\alpha(E)\}.} \tag{5}
$$
Suppose in addition that $H$ is positive and, for some $1<a\le b<\infty$ and $C\ge1$,
$$
 C^{-1}(y/x)^{-b}\le H(y)/H(x)\le C(y/x)^{-a}
 \qquad(y\ge x\ge x_0). \tag{6}
$$
Then
$$
 \boxed{S(n)=H(n)n^{o(1)}
 \quad\Longleftrightarrow\quad
 \mu(U)\le n\Phi(U)+nH(n)n^{o(1)}
 \quad(U\subset F_n)} \tag{7}
$$
The inequality is required for every measurable subset of the faster domain. The error on the right is uniform in $U$, equivalently $E(n)\le n^{1+\epsilon}H(n)$ eventually for every $\epsilon>0$. Replacing the left side by $S\asymp H$ and the error by $O(nH(n))$ gives another equivalence. When (7)'s conditions hold, both logarithmic envelopes of the survival curve agree with those of $H$. In particular, if $H(n)=n^{-\gamma+o(1)}$ under (6), the cut condition is necessary and sufficient for convergence to $\gamma$.

**Proof.** For integers $n\ge1$, put $D(n)=\mathcal{D}_X(n)$. Three cut bounds are
$$
 \max\{E(n),\ n H(2n)\}\ \le D(n)\ \le
 E(n)+\mu(B_n)+n H(n). \tag{8}
$$
For the lower bound try $B_{2n}$, whose flux is at most the sum of the component fluxes. For the upper bound intersect a competing cut $U$ with $F_n$. New entrances can occur only from $B_n$, of total exit area at most $H(n)$. The area lost is at most $\mu(B_n)$. Also
$$
 \mu(B_n)=nH(n)+\int_n^\infty H(t)\,dt . \tag{9}
$$
This follows by summing the individual clocks and holds with atoms.

Since $S$ decreases, $S(2n)\le D(n)/n$. Conversely if $S(n)\le n^{-c}$ eventually for any $c>1$, then $D(n)=O(n^{1-c})$. Finite mean gives $\alpha(S)\ge1$ and $D(n)\to0$. Together these show $\alpha(S)=1+\alpha(D)$, including the endpoints 1 and infinity. The lower side of (8) gives the upper bound in (5), using monotonicity of $H$ to sample even indices. If $1<c<\min\{\alpha(H),1+\alpha(E)\}$, the upper side and (9) give $D(n)=O(n^{1-c})$, proving (5), including the case of minimum 1 by the finite-mean bound.

Under (6), (8)–(9) give $D(n)\gtrsim nH(n)$ and $D(n)\lesssim nH(n)+E(n)$. If $S(n)\le H(n)n^{o(1)}$, summing by (6) with arbitrarily small slack less than $a-1$ gives $D(n)\le nH(n)n^{o(1)}$, proving necessity. Conversely, the cut bound gives this last estimate and hence $S(n)\le H(n)n^{o(1)}$ by halving the time. To obtain the essential lower bound, take $m=\lceil n^{1+\delta}\rceil$, $\delta>0$. Then
$$
 D(m)/(nH(n))\lesssim (m/n)^{1-a}m^{o(1)}\to0,\qquad
 (m-n)S(n)\ge D(n)-D(m).
$$
It follows that $S(n)\gtrsim H(n)n^{-\delta}$ for each $\delta$. With constant-factor estimates use $m=\lceil Kn\rceil$ for a sufficiently large fixed $K$. This proves (7). In particular a large mean duration at one barrier gives an integrated lower bound. Passing to a pointwise lower bound requires control of yet longer excursions.

In the important special case $H(n)=n^{-\gamma+o(1)}$, $1<\gamma<\infty$, **(6) can be omitted**. The criterion becomes $\alpha(E)\ge\gamma-1$. Necessity follows from (5). For sufficiency (5) gives $\alpha(S)=\gamma$, hence $D(m)\le m^{1-\gamma+o(1)}$ by summation, whereas (8) gives $D(n)\ge n^{1-\gamma+o(1)}$. Taking $m=\lceil n^{1+\delta}\rceil$ again proves the matching bound on the upper logarithmic exponent. This argument requires $\gamma>1$.

### 3.1 A finite-order correlation test

The cut bound in (7) also has an equivalent test using returns to the same group of layers. Assume (6) and take any integer $p>b$. For each $n$, partition $F_n$ into $m_n=n^{o(1)}$ measurable groups $G$, for example by dyadic ranges of $\tau_v$. Let $\sigma_n(x)=\min\{h\ge1:f^h x\notin F_n\}$ on $F_n$, with infinite minimum allowed. Define
$$
 J_p(n)=\sum_G\int_G
 \left(\sum_{0\le h<\min(n,\sigma_n(x))}\mathbf{1}_G(f^h x)\right)^{p-1}d\mu(x).
$$
Then
$$
 S(n)=H(n)n^{o(1)}
 \quad\Longleftrightarrow\quad J_p(n)\le n^p H(n)n^{o(1)} . \tag{7a}
$$
In particular when $b<2$, only a sum of two-time overlaps is needed. Each overlap stops at the first departure from the faster domain. No return information after crossing into $B_n$ is used. Later times in a tuple may coincide.

Indeed an excursion hitting $B_n$ costs probability at most $H(n)$. On any remaining excursion of length greater than $n$, group $G$ contributes at least $\sum_{j=1}^{k_G} j^{p-1}\ge k_G^p/p$ to the tower sum for $J_p$, where $k_G$ counts its positions among the first $n$. This counts only tuples whose first position is earliest. Convexity gives
$$
 S(n)\le H(n)+p\,m_n^{p-1} n^{-p}J_p(n),\qquad
 J_p(n)\le\mathbb{E}_\nu[T\min(T,n)^{p-1}]. \tag{7b}
$$
The second bound counts every possible first position and allows the rest anywhere in its forward window. For nonnegative integer $T$, the expectation is bounded by
$$
 p\sum_{j=0}^{n-1}(j+1)^{p-1} S(j)+n^{p-1}D(n)
$$
by summing differences of $t\min(t,n)^{p-1}$. If $S(j)\le H(j)j^{o(1)}$ at large $j$, (6) bounds the sum by $n^p H(n)n^{o(1)}$ because $p>b$. The tail term satisfies the same bound since $a>1$. This proves necessity. The first bound of (7b) and the lower-bound argument after (9) prove sufficiency. For bounded $m_n$ the same proof gives the constant-factor version.

### 3.2 Branching layers

Suppose a finite alphabet labels daughters, with area and parent-edge flux at word $v$ equal to $A_*\prod_{i\in v}a_i$ and $w_*\prod_{i\in v}w_i$. Assume no other edges, equal flux in both directions on each edge, the root edge to the exterior, $0<w_i<a_i$, and $\sum a_i<1$. In our normalization the exterior edge has flux 1. Then $\phi_v$ is the parent-edge flux times $1+\sum w_i$, and $\tau_v=\tau_*\prod d_i$ with $d_i=a_i/w_i>1$. Under (7)'s cut bound the exponent is the unique $\gamma>1$ solving
$$
 \sum_i w_i d_i^\gamma=1. \tag{10}
$$
Indeed the sum at 1 is less than 1 and increases to infinity. Give each daughter weight $w_i d_i^\gamma$. The products on the first words with clock at least $t$ sum to 1 by finite repeated subdivision, since the minimum growth is greater than 1. Their clocks lie between $t$ and $t\max d_i$. The unweighted edge fluxes on that frontier thus sum to $\asymp t^{-\gamma}$, and adding all descendants gives just a constant geometric factor. This proves (6) with $a=b=\gamma$. This calculation uses every branch on the frontier. The scaling equation has precedents in [tree models](https://arxiv.org/abs/0801.2756). The deterministic condition for it to apply is the issue here.

## 4. A test using visits, and its limitation

### 4.1 Two separate moment estimates

Group cells by $2^j\le\tau_v<2^{j+1}$, $j\ge0$. Keep the original cell boundaries when counting visits. On one excursion let $V_j$ be the number of such visits and $W_{ji}$ their individual durations. Write $\lambda_j=\mathbb{E}_\nu V_j$, the sum of the fluxes in the group. Expectations of sums of visit functions can be taken directly over cell entry sets by the tower formula. In particular the first estimate below uses only contiguous sojourns. The second measures repeated returns, possibly after long absences.

Assume (6) and for $p,q>1$ assume
$$
 \mathbb{E}\sum_{i=1}^{V_j} W_{ji}^p\le K_j\,2^{jp}\lambda_j,\qquad
 \mathbb{E} V_j^q\le K_j\lambda_j,\qquad
 1\le K_j=2^{o(j)}. \tag{11}
$$
If $r=pq/(p+q-1)\ge b$, then $S(n)=H(n)n^{o(1)}$. If $r>b$ and $K_j$ are bounded then $S\asymp H$. No bound on joint probabilities between different groups is required.

To prove it set $N_j=\sum_i W_{ji}$. By convexity,
$N_j^r\le V_j^{r-1}\sum_i W_{ji}^r$, interpreted as zero at zero visits. On the measure counting visits over incoming area, apply Hölder with $r/p+(r-1)/(q-1)=1$. This gives
$$
 \mathbb{E} N_j^r\le K_j\,2^{jr}\lambda_j. \tag{12}
$$
For $2^k\le n<2^{k+1}$ the probability of any visit in groups $j\ge k$ is at most $H(2^k)$. On the remaining event use the triangle inequality in $L^r$ and Markov's inequality to get
$$
 S(n)\le H(2^k)+ n^{-r}\left(\sum_{j<k} 2^j(K_j\lambda_j)^{1/r}\right)^r .
$$
By (6), $\lambda_j\le C' H(n)(n/2^j)^b$, enlarging the constant for initial groups. Thus the last term is bounded by $H(n)n^{o(1)}$, with a bounded factor for $r>b$ and bounded $K_j$. The summation and lower-bound argument of §3 now apply. This proves the test, including the borderline $r=b$.

The same reasoning allows oscillating layer data. For instance take tail values $H(2^j)=c\,2^{-\sum_{i=1}^j b_i}$ with $1<a\le b_i\le b$. Between dyadic points any decreasing interpolation satisfies (6) with adjusted constant. Alternating long blocks of $a$ and $b$, each dominating the total previous length, force lower and upper exponents $a,b$ if (11) holds with $r\ge b$. These are conditional implications for a specified map. Existence of a limiting log ratio would itself allow oscillations in finite-window logarithmic slopes.

### 4.2 Sharp obstruction from coupling

We give a deterministic example showing the loss in (12) matters even if one knows the **entire marginal distributions** behind (11). It attains the threshold $4/3$ for $p=q=2$. It also distinguishes failure of the logarithmic limit from noisy local slopes. These examples are area-preserving piecewise translations, outside the analytic twist class. They isolate what is missing from coarse data.

Use weighted finite words, one per excursion type. A symbol denotes a cell. Durations in parentheses mean repetitions, with duration 1 when omitted. A word of weight $w$ has one rectangle of area $w$ per time position and one extra exterior position, cyclically permuted by translations. Take height 1 and width $w$, arranging the half-open rectangles by symbol in a finite strip. This gives an invertible area-preserving map, with the region consisting of all nonexterior symbols. Each symbol occupies the same total area in every variant below, so one can use the same strips for the symbols. Normalize weights by their common total entry weight. Finiteness follows from the geometric sums below. Fix any integer $h\ge1$. Use a root $O$, a chain $C_1,C_2,\ldots$, and another branch $B,A$.

* For $k\ge1$ give weight $8^{-k}$ to the word going from $O$ successively to $C_k$ and back along the chain to $O$, spending $4^k$ steps at the turning cell $C_k$, one at each other position.
* Independently of that list, include for every $k\ge1$ two words of the form
$$
       O\,B(h)\,[A(w) B(h)]^v\,O .
$$
Put $m=4^k,\ l=2^k,\ \delta=16^{-k}/k^2$. Give the word with $v=m$ weight $\delta$, and the word with $v=1$ weight $m\delta$. In the **paired** assignment the first uses $w=l$ and the second $w=1$. In the **separated** assignment interchange these durations.

Pair on any fixed subset of the indices and separate on the complement. Total area is finite since auxiliary total time at $k$ is $O_h(m\delta(l+1))$. All untimed cell itineraries with their weights coincide, and every cell has identical incoming flux and duration distribution under that flux. Indeed the two words each contribute $m\delta$ visits to $A$ by weight. Even all weighted counts of strings of at most $h$ consecutive time symbols, including the exterior, coincide. No such string sees two distinct $A$-runs or both an $A$ and a symbol beyond its adjacent buffers. Strings meeting $A$ are counted from the single-run histogram, and all others are unchanged. The length $h$ can be fixed arbitrarily far in advance.

For $C_i$ the flux before normalization is $8^{-i}+2\sum_{k>i}8^{-k}$, and its area is $4^i8^{-i}+2\sum_{k>i}8^{-k}$. Thus $H(t)\asymp t^{-3/2}$. A high dyadic group contains boundedly many cells, visited at most twice each with durations $O(2^j)$. For low groups the auxiliary second moments in (11) converge since
$\sum_k(\delta m^2 + m\delta l^2)<\infty$. Hence (11) holds for $p=q=2$ with bounded constants. Moreover the law of counts per group and the marginal visit lengths are the same in every variant.

The chain contribution is $\asymp n^{-3/2}$, since its lengths are $4^k+2k$. Separated words have lengths $O_h(4^k)$ and $O_h(2^k)$ at respective weights $\delta,m\delta$, giving a combined $O_h(n^{-2})$ tail. At paired indices the rare word has length $\asymp_h 8^k$ at weight $\delta$, and the other has bounded length. This gives the following three behaviors.

1. All separated gives limit $3/2$.
2. All paired gives limit $4/3$, by summing $16^{-k}/k^2$ above the time threshold.
3. Pairing just $k_i=2^{2^i}$, $i\ge1$, gives liminf $4/3$ and limsup $3/2$. Globally the tail lies between $c n^{-3/2}$ and $C_h n^{-4/3}$. At $n=8^{k_i}-1$ the rare word supplies at least a constant times $\delta_{k_i}$. At $n=8^{2k_i}$ for large $i$ those through index $k_i$ have ended and the remaining paired weight is $O(16^{-k_{i+1}})=o(n^{-3/2})$.

Thus the coupling alone can change either the exponent or its existence. In particular (11) with $p=q=2$ cannot guarantee a $3/2$ prediction in the general measure-preserving setting.

## 5. A fixed analytic resonance

**Theorem B.** Define the plane map and constants
$$
\begin{aligned}
 d&=1/100,\quad e=7/1000,\quad J=[.040,.041],\\
 H_0(x)&=\tfrac7{10}(1-4x)(1+2x^2)(1-x^{101}),\qquad
 \rho(x)=\frac{x^6}{x^6+d^6},\\
 g(x)&=\rho(x)H_0(x),\qquad P(x)=2x+g(x),\\
 f(x,y)&=(y,P(y)-x).
\end{aligned} \tag{13}
$$
All finite decimals are exact. The map is a global real-analytic diffeomorphism with determinant 1, twist $\partial x'/\partial y=1$, inverse $(P(x)-y,x)$, and reversing involution $(x,y)\mapsto(y,x)$.

Take the homoclinic region $R$ constructed below, and $Q=(0,d)^2$. Let $M_Q$ be the maximum number of consecutive positions in $Q$ on an $I$-excursion, zero for no visit. For $s\downarrow0$ put
$$
 B(s)=\{0<x,y<s,\ |x-y|<s^{7/2}\},\qquad U_s=B(s)\cap X .
$$
Then
$$
 \boxed{\begin{aligned}
 \nu(M_Q\ge n)&\asymp n^{-14/5},\\
 \mu(U_s)&\asymp s^{9/2},\qquad \Phi(U_s)\asymp s^7,\\
 1\le\liminf\frac{-\log S(n)}{\log n}
 &\le\limsup\frac{-\log S(n)}{\log n}\le14/5 .
 \end{aligned}} \tag{14}
$$
We prove all assertions at the fixed coefficients in (13). At the origin the derivative has trace 2 and a nontrivial Jordan block. The sixth-order vanishing of $g$ determines the long-visit scale. Its behavior away from zero permits certification of access from outside.

### 5.1 Exact finite inequalities

Here are all the numerical bounds used for the geometry and shooting arguments. They are rational inequalities certified by the enclosed program. For clarity, we give the interval procedure as well. Write $P'=2+g'$.

| Range | Enclosure or inequality |
|---|---|
| $x\in[.99,1]$ | $P'>150,\ P(.99)<0,\ P(1)=2$ |
| $x\in[-.15,-.13]$ | $P'<-1.3,\ P(-.15)+.15>1,\ P(-.13)+.13<.99$ |
| $x\in[-.13,.25]$ | $x+g(x)<.99$ |
| $x\in[0,.041]$ | $P(x)<.99$ |
| $x\in J$ | $.668<P(x)<.671$ |
| $x\in[.65,.68]$ | $-1.05<P(x)<-.72$ |
| $x\in[-1.1,-.75]$ | $P(x)>3$ |
| $x\in[0,d]$ | $.6<H_0(x)<.8,\quad g(e)>.06$ |
| $0<x\le e$ | $g'>0,\quad g''>0$ |

Use rational intervals, with the actual range of each integer power on its interval. For $\rho$ apply the increasing function $v/(v+d^6)$ to the interval for $x^6$. Differentiate $H_0$ by the product rule. For the last row check positivity of
$$
 xH_0'+6(1-\rho)H_0,\quad
 x^2H_0''+12x(1-\rho)H_0'+6(1-\rho)(5-12\rho)H_0 ,
$$
which equal $xg'/\rho,x^2 g''/\rho$ away from zero. Elsewhere use $g'=\rho H_0'+6\rho(1-\rho)H_0/x$ where needed. Bisect any range until the claimed strict inequalities hold on each closed piece. The exact code bounds the bisection depth and fails on unresolved comparisons. We will also use $c_1 x^6\le g(x)\le c_2 x^6$ on $[0,d]$ for fixed positive constants, immediate from the formula and the table.

### 5.2 The boundary and the entrance

The fixed point $(1,1)$ is hyperbolic since its trace $P'(1)>2$. For $t\in[-.15,1]$ take $z_0=t$ and solve on $j\ge1$
$$
 z_j=(P|_{[.99,1]})^{-1}(z_{j-1}+z_{j+1}),\qquad .99\le z_j\le1 .
$$
The inverse covers the needed arguments in $[.84,2]$. The simultaneous substitution is a contraction of the closed sequence box in supremum norm with constant $2/150$, by §5.1. Denote its unique solution's first entry by $h(t)$. Starting the iteration with all ones leaves the tail identically 1 after any finite number of substitutions, so uniform convergence gives $z_j\to1$. The contraction estimate gives $h(1)=1$ and Lipschitz constant at most $1/148$ in $t$. The function is $C^1$ by the implicit function theorem in bounded sequences, since the inverse branch extends smoothly past the compact argument interval and the derivative of substitution has norm below 1. The data $(h(t),t)$ have a backward orbit converging to $(1,1)$. Their image is the unstable arc $(t,u(t))$ with $u(t)=P(t)-h(t)$.

There is a unique $c\in(-.15,-.13)$ with $u(c)=c$, by the endpoint signs and derivative bounds. On $(c,1)$, $u(t)<t$. This follows through .25 by §5.1 and thereafter by $g(t)<0,\ h(t)>t$. The graph for $c\le t\le1$ and its reflection form a simple closed curve, meeting only at the endpoints, with transverse intersection at $c$ since $u'(c)<-1$. The reflection is stable by reversibility. Define $R$ as the bounded open interior. In particular the map has a transverse homoclinic point and hence a horseshoe for an iterate by the Smale–Birkhoff theorem. This last dynamical consequence is not needed in the estimates.

Explicitly, setting $t=\max(x,y)$, the interior is
$$
             c<t<1,\qquad u(t)<\min(x,y).
$$
Indeed this bounded open set is connected by segments to the diagonal, and its only boundary is the two arcs, because $u(c)=c$ and $u(1)=1$. The Jordan curve theorem therefore identifies it with the bounded component. In particular $[0,.041]^2\subset R$.

Write $W=J\times(0,d)$. For $w=(x_0,x_1)\in W$ set
$$
 a=P(x_0)-x_1,\quad b=P(a)-x_0,\quad z=P(b)-a .
$$
Then $.65<a<.68,\ -1.1<b<-.75,\ z>1$. Since $u(a)<0<x_0<a$ and $u(a)<b<a$ (use $h(a)>x_0$), both $(a,x_0)$ and $(b,a)$ are in $R$, while $(z,b)$ is outside. In particular
$$
                f^{-2}W\subset I,\qquad L>0 . \tag{15}
$$
This gives exact control of the sampling ensemble.

### 5.3 Elliptic island

At $b_*=1/4$ we have $g(b_*)=0$. Expand $P(b_*+z)-2b_*=t z+A z^2+B z^3+O(z^4)$. Direct rational Taylor arithmetic gives
$$
 -1.16<t<-1.14,\quad -2.81<A<-2.79,\quad -5.61<B<-5.59,
 \quad 6<A(2a_0+a_2)+3B/4<7 ,
$$
where $a_0=A/[2(2-t)]$, $a_2=A/[2(t^2-2-t)]$. The linear multipliers are $e^{\pm i\omega}$, $2\cos\omega=t$, with no resonance of order 1 through 4.

We use the classical elliptic Birkhoff normal form through degree three and the Moser invariant-curve theorem. In the form needed, for a real-analytic area-preserving planar map at an elliptic fixed point without these resonances, the cubic normal form is a rotation with angle $\pm\omega+\beta r^2$ up to a map error $O(r^4)$ in Cartesian coordinates. If $\beta\ne0$ there are invariant simple closed curves arbitrarily close to and enclosing the point. See [§4.5 and Theorem 4.6 for the normal form and stability criterion](https://numdam.org/item/10.5802/ahl.216.pdf#page=13) and [the invariant-curve formulation](https://www.sciencedirect.com/science/article/pii/0167278910003477). The specific nonzero coefficient check follows directly.

If $\beta=0$, taking the first coordinate of the inverse normal form on a radius circle gives a formal periodic parametrization $X(\theta)$ of displacement from $b_*$ satisfying
$$
 X(\theta+\omega)+X(\theta-\omega)-tX(\theta)
   =A X(\theta)^2+B X(\theta)^3+O(\epsilon^4).
$$
This follows since the next first coordinate equals the current second coordinate, and the scalar recurrence holds in both directions. By phase and radius scaling the linear term is $\epsilon\cos\theta$. The degree-two Cartesian change has just the constant and second harmonics at this order. Comparing terms gives $\epsilon^2(a_0+a_2\cos2\theta)$. At degree three the cosine first harmonic of the left side vanishes, while that on the right has coefficient $A(2a_0+a_2)+3B/4\ne0$. This contradiction proves the twist. The point is interior by §5.2, so the invariant curves enclose a positive-area island in $R$.

## 6. The long-visit estimate from above

Coordinates along a path obey
$$
 x_{i+1}-2x_i+x_{i-1}=g(x_i). \tag{16}
$$
We first bound the area of all points starting a visit to $Q$ that lasts at least $n$, irrespective of any past history outside $Q$. The following estimates use constants independent of $n$.

**Interior estimate.** If $0<x_0,\ldots,x_n<d$ satisfy (16) at the interior indices, then in the middle third
$$
 x_i\le C n^{-2/5},\qquad |x_{i+1}-x_i|\le C n^{-7/5}. \tag{17}
$$
For the first bound, starting at an index with both distances to the ends at least $n/5$, choose a direction in which the next value is at least the present value $v$. This exists by convexity. Successive first differences in that direction increase by at least $c_1 v^6$ until the end. Within $\lceil C_0 v^{-5/2}\rceil$ steps one must at least double $v$, or the segment has already ended. Indeed the net increase in $m$ steps is at least $c_1v^6m(m-1)/2$. Repeat from each doubling. The times sum to at most $C v^{-5/2}$, absorbing ceilings because each starting value is below $d<1$. Unlimited doubling is impossible. This gives $n/5\le C v^{-5/2}$. For the difference bound, monotonicity of first differences bounds a positive difference by the forward displacement over $\lfloor n/10\rfloor$ steps divided by that length, and a negative one in magnitude by the backward analogue. These positions are in the preceding range for large $n$. Finitely many smaller cases are absorbed in the constants.

An entry $z\in Q\setminus fQ$ with at least $n$ positions in $Q$ provides exactly such a sequence of $n+1$ coordinates. Its images at the middle-third indices all fit into an area $O(n^{-9/5})$ by (17), since $(x,y)\mapsto(x,y-x)$ has unit determinant. Those different levels are disjoint by the most recent $Q$-entry. Thus the area of these entries is $O(n^{-14/5})$. Counting all qualifying starts on the $R$-excursions by §2 bounds their expected number by this area divided by $L$, as $Q\subset R$. The probability of at least one is bounded above by the same quantity, regardless of repeats.

## 7. Lower estimate from the incoming lobe

The fact that points can stay near a parabolic point for a long time does not establish how much of the incoming lobe gets there. We construct a strip of initial data in (15) for every large time.

### 7.1 A positive decreasing orbit and its spacings

For each $x_0\in J$ there is a unique $x_1\in(0,e)$ giving $x_i\downarrow0$ strictly and $0<x_i<e$ for all $i\ge1$. To see this, vary $x_1$ over $[0,e]$ and stop at the first index $i\ge1$ with $x_i\le0$ or $x_i\ge x_{i-1}$. The low and high stopping sets are nonempty at 0 and $e$ respectively, the latter since $g(e)>.06$. They are disjoint and relatively open. At equality to zero the following term is strictly negative, and at positive equality to the preceding term the following difference is strictly positive. This also proves openness in the equality cases by continuity at all preceding strict tests. Hence some path never stops. Its limit must solve $g(x)=0$ in $[0,e]$, giving 0. Two such paths with the same $x_0$ and different $x_1$ have an increasing positive separation in the order of their $x_1$'s, by (16) and monotonicity of $g$. This proves uniqueness. The graph is continuous in $x_0$ by compactness and the same open stopping tests jointly in the two initial data. In particular $x_1$ stays in a compact subinterval of $(0,e)$ on $J$.

Put $d_i=x_{i-1}-x_i>0$ for $i\ge1$, so $d_i-d_{i+1}=g(x_i)$ and $d_i\downarrow0$. Uniformly for $x_0\in J$,
$$
 x_i\asymp i^{-2/5},\qquad d_i\asymp i^{-7/5}\qquad(i\ge1). \tag{18}
$$
Here are details avoiding any differential approximation. By telescoping squares,
$$
 d_i^2=\sum_{j\ge i}g(x_j)(d_j+d_{j+1})
 \ge c_1\sum_{j\ge i} x_j^6 (x_j-x_{j+1})
 \ge c_1 x_i^7/7 .
$$
Also $d_{i+1}^2\le2c_2\sum_{j\ge i+1}x_j^6 d_j\le 2c_2 x_i^7/7$ by the other integral sum. Adding $g(x_i)$ to $d_{i+1}$ gives $d_i\lesssim x_i^{7/2}$. Thus $x_{i-1}/x_i$ is uniformly bounded, and the mean value theorem gives $x_i^{-5/2}-x_{i-1}^{-5/2}\asymp1$. Summation gives (18).

### 7.2 A comparison solution of the difference equation

Lower the selected $x_1$ by $u>0$, keeping $x_0$ fixed. Write $y_i$ for the perturbed coordinates and $z_i=x_i-y_i$. While $0\le y_i\le x_i$, (16) gives
$$
 z_{i+1}-2z_i+z_{i-1}=b_i z_i,\qquad 0\le b_i\le g'(x_i),
$$
by convexity on $[0,e]$. Here $z_0=0,z_1=u$. In particular the errors and their first differences stay nonnegative as long as the test holds. For $i\ge2$, the reference spacings solve
$$
 d_{i+1}-2d_i+d_{i-1}=a_i d_i,\qquad
 a_i=\frac{g(x_{i-1})-g(x_i)}{x_{i-1}-x_i}\ge g'(x_i).
$$
This upper comparison is the reason for perturbing on just one side. A second solution for these $a_i$ is
$$
 Y_i=d_i\sum_{j=1}^{i-1}(d_j d_{j+1})^{-1}\quad (i\ge1).
$$
Indeed $d_iY_{i+1}-d_{i+1}Y_i=1$, and subtracting successive identities gives the recurrence. From (18),
$$
 Y_i=O(i^{12/5}),\qquad
 |Y_{i+1}-Y_i|\le g(x_i)\sum_{j<i}(d_jd_{j+1})^{-1}+1/d_i
 =O(i^{7/5}).
$$
Let $Z_i$ solve the comparison recurrence with $Z_1=u$, $Z_2=(2+\max_{[0,e]}g')u$. Both its value and its forward difference dominate those of $z_i$ starting at 1, by induction using $a_i\ge b_i\ge0$. The coefficients expressing $Z$ in the two solutions $d,Y$ are $O(u)$ by the unit determinant at indices 1 and 2 and the uniform bounds there. Consequently
$$
 0\le z_i\le C u i^{12/5},\qquad
 0\le z_{i+1}-z_i\le C u i^{7/5}. \tag{19}
$$
The estimates hold up to the first violation, including the value computed from the last admissible index. If $0<u<\eta N^{-14/5}$ for a sufficiently small fixed $\eta>0$, the first estimate and (18) give $z_i<x_i/2$ through $i=N$. A first violation there is impossible. This proves the uniform width claim without assuming that visits originate uniformly near the parabolic point.

### 7.3 Counting the strip

Take $N=2n+2$. The set of $(x_0,y_1)$ above has area $|J|\eta N^{-14/5}$, is in $W$, and has $(y_i,y_{i+1})\in Q$ for $1\le i<N$ (set $y_0=x_0$). For each initial point these are successive levels of a single contiguous visit beginning at $i=1$, since $x_0>d$. By (15) the strip pulls back two steps without loss to the prescribed incoming lobe. This proves the first lower bound of (14). In particular $S(n)\ge\nu(M_Q\ge n+1)$, and $S(n)\le\mathbb{E} T/n$, giving the bounds on the full exponent.

## 8. Flux and area at the parabolic point

For small $s$, $B(s)\subset Q$ and $|B(s)|\le2s^{9/2}$. In coordinates $v=y-x$ the map sends $(x,v)$ to $(x+v,v+g(x+v))$. On $B(s)$, the change in $v$ lies in $[0,c_2s^6]$. Leaving the velocity interval requires a strip of area at most $c_2s^7$. Otherwise the new second coordinate can leave $(0,s)$ only if $y$ is within $s^{7/2}$ of an endpoint, costing at most $4s^7$ in $(y,v)$ coordinates. Hence the raw flux is $O(s^7)$. The accessible flux is at most the raw flux since a successor in $R$ of a point in $X$ is in $X$.

For $n\le i\le 2n$ the strip in §7.3 has
$$
 0<y_i,y_{i+1}\lesssim n^{-2/5},\qquad
 |y_{i+1}-y_i|\lesssim n^{-7/5}
$$
by (18)–(19). Choose a sufficiently large constant $C$ and $n=\lceil(C/s)^{5/2}\rceil$. All these positions are in $U_s$, because their backward paths reach $I$ and both strict scale constraints hold. For different $i$ their image sets are disjoint by the most recent $Q$-entry, giving $\mu(U_s)\gtrsim n\cdot n^{-14/5}\asymp s^{9/2}$. Each of the same paths enters $U_s$ at least once, since $W$ is outside $Q$. Counting their first entrances using the tower gives $\Phi(U_s)\gtrsim n^{-14/5}\asymp s^7$. This proves (14).

The ratio $\mu(U_s)/\Phi(U_s)\asymp s^{-5/2}$ identifies the time scale, and the flux at $s\asymp n^{-2/5}$ has exactly the order of $\nu(M_Q\ge n)$. The strip and interior estimates are essential for the identification. The clock alone gives only a mean. For a fixed sufficiently small $\kappa>0$, the between-cut areas $\mu(U_s\setminus U_{\kappa s})$ are also $\asymp s^{9/2}$ by subtraction with the two-sided bounds.

### 8.1 Closing the connection to Theorem A

There is an explicit layer partition for which one can now compute $H$ up to bounded factors, and isolate a correlation estimate for the **full** exponent. Fix a sufficiently small $s_0>0$, let $s_j=s_0\kappa^j$, and take the cells
$$
 C_j=U_{s_j}\setminus U_{s_{j+1}}\quad(j\ge0),\qquad C_*=X\setminus U_{s_0}.
$$
Subadditivity of flux gives
$$
 \Phi(U_{s_j})-\Phi(U_{s_{j+1}})\le\Phi(C_j)
 \le\Phi(U_{s_j})+\Phi(U_{s_{j+1}}).
$$
For the upper bound, an entry comes from outside the larger set or from the smaller set. By (14) choose $\kappa$ small enough for the lower bounds for both differences of areas and differences of fluxes. Thus
$$
 A_j\asymp s_j^{9/2},\quad \phi_j\asymp s_j^7,\quad
 \tau_j\asymp s_j^{-5/2},\quad H(n)\asymp n^{-14/5}. \tag{20}
$$
Indeed the qualifying indices are sandwiched between two tails of a geometric sequence with starting indices differing by a bounded number. The one extra cell has finite mean duration. This verifies (6) with $a=b=14/5$.

In fact the probability of ever hitting $C_j$ is $\asymp\phi_j$. The upper bound follows by counting visits. For the lower bound the strip of §8 hits $U_{s_j}$ with probability at least $c s_j^7$, whereas ever hitting $U_{s_{j+1}}$ costs at most $C\kappa^7 s_j^7$. Decrease $\kappa$ once more if necessary. Moreover, within a single visit to $Q$, the indices in $B(s)$ form an interval of integers. This follows from convexity of the coordinates and monotonicity of their differences in (16). Hence each $C_j$ has at most two runs during that visit. Each such run has length $O(\tau_j)$, since a longer one would have a middle point in $B(s_{j+1})$ by (17) with the length of that run in place of $n$. Here constants may depend on $\kappa$. So single-run durations in every sufficiently deep cell have uniform moment bounds on their own mean scale.

For clarity, the precise remaining obstruction for this partition can be written as a sum of **triple** overlaps. In (7a) take $p=3$, $G=F_n\cap Q,\ F_n\setminus Q$, dropping empty groups. Expand the square as a sum over two forward lags. From $J_3(n)$ delete all contributions in $Q$ for which the entire segment from the first position through the later lag stays in $Q$. Call the remainder $J_*(n)$. It uses only triples outside $Q$ and triples in $Q$ spanning different visits, always stopping when leaving $F_n$. Then
$$
 \begin{aligned}
 \alpha(S)&=\min\left\{\frac{14}{5},
 3-\limsup_{n\to\infty}\frac{\log(1+J_*(n))}{\log n}\right\},\\
 S(n)\asymp n^{-14/5}
 &\quad\Longleftrightarrow\quad J_*(n)=O(n^{1/5}),\\
 S(n)=n^{-14/5+o(1)}
 &\quad\Longleftrightarrow\quad J_*(n)\le n^{1/5+o(1)} .
 \end{aligned} \tag{21}
$$
Indeed a single $Q$-run of length $w$ accounts for at most $w\min(w,n)^2$ deleted triples. By §6 the expected number of runs of length at least $k$ is $O(k^{-14/5})$. Summing differences of $w\min(w,n)^2$ against this bound gives
$O(\sum_{k\le n}k^{2-14/5}+n^2\sum_{k>n}k^{-14/5})=O(n^{1/5})$. Thus (7a) gives both equivalences. For the first line, (7b) gives the lower bound on $\alpha(S)$. Conversely $\alpha(S)\le14/5$ by (14). If $\alpha(S)>1$, for every $1<c<\alpha(S)$ the upper expectation in (7b) is $O(n^{3-c})$ by $S(j)=O((1+j)^{-c})$. Let $c\uparrow\alpha(S)$. If $\alpha(S)=1$ the expectation is at most $n^2\mathbb{E} T$. This proves the opposite bound in both cases.

### 8.2 An independent finite certificate on the analytic map

The following explicit, deliberately small lower bounds can be checked without solving for the graph in §7. Use the closed rectangle $D_0\subset W$ defined by
$$
 .0405\le x_0\le .0405+10^{-17},\qquad
 60535646394439735\le10^{19} x_1\le60535646394439745 .
$$
Its area is $10^{-35}$. For **every** point of this rectangle the verifier proves
$$
 (x_i,x_{i+1})\in Q\quad(1\le i\le100000),\qquad
 (x_i,x_{i+1})\in B(1/400)\quad(50000\le i\le100000).
$$
To reproduce the interval calculation write $v_i=x_i-x_{i-1}$, set $D=10^{45}$, and store endpoints as integers in units of $1/D$. Initialize $v_1$ by interval subtraction. At an endpoint $x_i=k/D$ let
$$
 G(k)=\left\lfloor
 \frac{7(D-4k)(D^2+2k^2)k^6}
      {10 D^2(k^6+(D/100)^6)}
 \right\rfloor .
$$
This floors the scaled force with the last factor $1-x_i^{101}$ replaced by 1. The change before flooring is between 0 and 1 since the remaining unscaled product is below 1 on $[0,e]$ and $D(1/100)^{101}<1$. At each step check $0<x_i<e$ throughout the current interval. Since $g$ is increasing there, update the lower and upper endpoints of $Dv_{i+1}$ by adding respectively $G(k_{\rm lo})-1$ and $G(k_{\rm hi})+1$ to those of $Dv_i$. Add the resulting velocity interval to the position interval for $x_{i+1}$. For the second test the threshold on $|v_{i+1}|$ is exactly $20^{-7}$. This proves the enclosure by induction with no trajectory sampling.

By (15) the entry time is two iterates before position $(x_0,x_1)$. Also $R\subset(-8,1)^2$, since $u(t)\ge-.3-1$ on $[c,0]$ and $u(t)\ge-0.7\cdot3\cdot3-1$ on $[0,1]$. Thus $L<81$. The finite conclusions include
$$
 S(100002)\ge10^{-35}/L>10^{-37},\qquad
 \Phi(U_{1/400})\ge10^{-35}/L,\qquad
 \mu(U_{1/400})\ge50001\cdot10^{-35}/L .
$$
For the last two statements use first entry into the cut and disjoint visit levels as in §8. These finite estimates complement the asymptotic argument and play no role in extrapolating it.

## 9. What is unresolved and what is checked

For the original mixed-resonance question, (1)–(9) apply to the actual map and to layers chosen from its cantori. They separate the measured hierarchy from other cuts that can be small because of correlated motion. The [deterministic data and tree calculation in §§II–IV](https://arxiv.org/abs/1706.02519) illustrate why a one-step layer table is attractive. The paired construction in §4 concerns only piecewise translations. For the fixed example, (14) gives a power-law contribution at all sufficiently large times, but leaves uncontrolled the long paths without a comparably long single visit to $Q$, including paths with many shorter visits. Equation (21) isolates the missing upper estimate. The cuts $B(s)$ shrink to the neutral point and are not asserted to be cantori. We prove a transverse tangle and KAM stability, without claiming a positive-area chaotic component or proving cantorus accessibility. In particular we have no proof of (6)–(7) for the exterior-accessible island hierarchy in a specific analytic resonance. Neither convergence nor nonconvergence of the **full** survival exponent is concluded.

The proofs use standard measure and integration facts (including monotone convergence, Hölder and the triangle inequality), elementary calculus, the contraction and implicit function theorems, the Jordan curve theorem, and the explicitly stated elliptic normal form and invariant-curve theorem. The optional horseshoe conclusion uses [Smale–Birkhoff](https://faculty.sites.iastate.edu/shansen/files/inline-files/Teschl.pdf#page=345), that a transverse homoclinic point to a hyperbolic fixed point of a smooth surface diffeomorphism gives a hyperbolic set conjugate to a two-symbol shift for an iterate. The analytic map satisfies the smoothness and invertibility requirements directly. Background on neutral-point intermittency in other systems includes [intermittent symplectic maps](https://www.math.stonybrook.edu/preprints/ims05-01.pdf). No mixing theorem from those systems is used here.

The accompanying verifier certifies the finite inequalities and Taylor calculation for (13), propagates the rectangle in §8.2, checks the scale arithmetic, and tests the variational, overlap and coupling arguments on exact finite systems. The infinite-time arguments and the external theorems are mathematical proofs or inputs, beyond the scope of the finite checks.
