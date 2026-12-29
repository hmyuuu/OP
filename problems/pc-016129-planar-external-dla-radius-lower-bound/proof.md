# Last-step competition and vacant squares in planar external DLA

**PC-16129 / PC-016129 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Use nearest-neighbor adjacency on the square lattice. For a finite occupied set $A$ define
$$
 B(A)=\{z:d_1(z,A)\le1\},\qquad U(A)=\mathbb Z^2\setminus B(A).
$$
Call the sites of $U$ fresh. This definition includes inaccessible components.
Start at $A_1=\{0\}$. The incoming walk stops on first entering $B$, necessarily at a site of $B\setminus A$. We take the limit of this law from infinity as in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-016129/). Write $A_\infty=\bigcup_n A_n$, $U_n=U(A_n)$, $U_\infty=\bigcap_n U_n$ and $R_n=\max_{z\in A_n}|z|_2$.

Here are two estimates for this process. All intervals in lattice sets include both endpoints. A lattice square of side $m$ is a translate of $\{1,\ldots,m\}^2$. Its side counts lattice sites. Distances $d_1$ count nearest-neighbor steps.

**Theorem 1 (local occupation).** For any nonempty finite deterministic $S$, put $N=|S|$ and
$$
 J=\#\{v:d_1(v,S)\le3,\ d_1(v,S^c)\le3\}.
$$
For $0<t\le N$, except on an event of probability at most
$\exp(-t^2/(4\cdot48^2 N))$, simultaneously for $n=1,2,\ldots,\infty$,
$$
 10|A_n\cap S|+\tfrac{20}{3}|U_n\cap S|
 \ \le\ 8N+50J+2+t . \tag{1}
$$
The argument uses only the uniform choice among possible last edges from a given penultimate site. In particular it does not require estimates on individual harmonic measures.

**Theorem 2 (permanent vacant squares).** Let $k\ge4$ be an integer. Center a guard square $G$ of radius $4k+1$ in the maximum norm at a lattice point $z$, with core $C$ of radius $k$ at the same center. For any finite or countable collection of pairwise disjoint guards disjoint from the seed, the indicators
$$
 {\bf1}\{C\subset U_\infty\}
$$
jointly dominate independent Bernoulli variables of parameter
$$
 p_k=\left(2^{-26100} k^{-26}\right)^{60k}. \tag{2}
$$
The scales may differ between guards, with their respective parameters. This also holds conditionally after a finite stopping time with the guards chosen from the history, provided they miss the current aggregate.

Two consequences, proved in Section 6, make the size of the improvement precise.

* Put $d_*=\frac45-\frac{27}{1225}p_4$. Almost surely
  $$
  \limsup_{r\to\infty}\frac{|A_\infty\cap\{|z|_2\le r\}|}{\pi r^2}
  \le d_*,\qquad
  \liminf_{n\to\infty}\frac{R_n}{\sqrt n}\ge \frac{1}{\sqrt{\pi d_*}}.
  \tag{3}
  $$
  The correction to $4/5$ is very small. A fixed excess over $d_*$ in the disk density has an exponentially small probability in the disk area. The same density ceiling holds for large squares.
* Almost surely, for every sufficiently large integer $m$, **every** lattice square of side $m$ in $[-e^m,e^m]^2$ contains a square of radius
  $$
  k(m)=\left\lfloor \frac{\log m}{4000\log\log m}\right\rfloor
  \tag{4}
  $$
  lying wholly in $U_\infty$. In particular even thickening the limiting aggregate by $k(m)$ in the maximum norm cannot cover any such square. All logarithms are natural.

Theorem 1.3 of [*Diffusion-limited aggregation: Boundary, vacancies and shape exclusion*, v2](https://arxiv.org/pdf/2610.37625v2) gives a positive permanent vacancy fraction with exponential tails. That result uses a harmonic kernel and a quadratic energy. Here the local count gives an explicit ceiling and a separate charge for fresh sites. The second theorem controls the arrangement of vacancies even on growing scales. For example, a periodic arrangement of isolated vacancies can have a positive vacancy fraction in every large box while containing no large vacant square. A vacant square in our result need not belong to a finite component of the complement. This distinction matters in comparing with [*Discrete Growth Models*, Part II](https://arxiv.org/pdf/math/9908030), which establishes infinitely many holes.

The requested power improvement and even $R_n/\sqrt n\to\infty$ remain open here. Section 7 quantifies the missing estimate.

## 2. The last step and the local count

### 2.1 A choice of predecessor

For an incoming walk started sufficiently far away let $v$ be its penultimate site and $x$ its attachment. Necessarily $v\in U$ and $x$ is one of the $b_v$ neighbors of $v$ in $B$. All these neighbors are in $B\setminus A$. We have $1\le b_v\le3$ because the walk arrived at $v$ from $U$. Given $v$, the $b_v$ choices are uniform. Indeed at each pre-absorption visit to $v$ the probabilities of the individual terminal edges are all $1/4$. Summing over visit times proves the assertion.

Only finitely many predecessors are possible. Taking a subsequential limit of their weights gives the same mixture description at infinity since the attachment marginal converges. Choose one such mixture for each state (there are only countably many states). We may thus reveal $v$ and then $x$ at each step. The predecessor is fresh before the step and lies in $B$ forever after it, so **no predecessor repeats**.

### 2.2 Drift

At a site $y\in B\setminus A$ let $t_y$ count its fresh neighbors, and put
$$
 f(0)=0,\qquad f(j)=j-2\quad(1\le j\le3).
$$
Use the score
$$
 H(A)=8|B|-10|A|+\sum_{y\in B\setminus A} f(t_y).
$$
Fix the predecessor $v$, write $b=b_v$, and suppose that $x$ is chosen. Let $t=t_x$, and $W$ be the $t$ fresh neighbors of $x$, including $v$. Exactly $W$ enters $B$. Its members are pairwise nonadjacent on this lattice. Each $w\in W$ therefore starts with $4-b_w$ fresh neighbors, where $1\le b_w\le4$ is measured just before the step.

An old site $y\in B\setminus(A\cup\{x\})$ losing $r>0$ fresh neighbors changes its score by
$$
 f(t_y-r)-f(t_y)\ge-r+2{\bf1}_{t_y=1}.
$$
This inequality handles simultaneous losses. Assign cost one per lost neighbor and retain the bonus two for those sole-neighbor sites adjacent to $v$. Write $\ell_x$ for their number, excluding $x$. At $w\ne v$ the birth plus the charged changes is at least
$f(4-b_w)-(b_w-1)\ge-3$, including $b_w=4$. At $v$ it is at least $3-2b+2\ell_x$. Hence
$$
 \Delta H\ge 8t-10-f(t)-3(t-1)+3-2b+2\ell_x
           =4t-2-2b+2\ell_x . \tag{5}
$$
Let $q$ and $s$ be the numbers of the $b$ choices having $t=1$ and $t=3$, respectively. Summing the right side of (5) over the choices and using $\sum_x\ell_x=(b-1)q$ gives
$$
 2(3-b)(b-q)+4s\ge0 .
$$
Thus the conditional mean is nonnegative even after revealing $v$. The gain comes from competition for the last fresh neighbor of a site. Losing it changes the score from $-1$ to zero.

We have $|\Delta H|\le48$. Indeed the cardinality terms cost at most $8\cdot3+10$, deleting $x$'s score costs at most one, the births at most three, and all old losses in absolute value at most nine by the one-step Lipschitz property of $f$. All site contributions changed lie within graph distance three of $v$.

### 2.3 Localization without a time cutoff

Let $H_S$ restrict every site sum of $H$ to $S$, retaining the global values of $B,t_y$. Let $D_i$ be the increment of the global score at step $i$ multiplied by the indicator that its predecessor belongs to $S$, with $i=2,3,\ldots$. The preceding conditioning gives nonnegative conditional mean given the past. Put $Q_n=\sum_{i=2}^n D_i$. Pathwise,
$$
 \sum_{i\ge2}D_i^2\le48^2N,\qquad
 |H_S(A_n)-H_S(A_1)-Q_n|\le48J .
$$
The second inequality uses the bound on the sum of absolute changes of all site contributions. Only predecessors in the two-sided strip counted by $J$ can produce a discrepancy.

For $0<\lambda\le1/96$ the process
$\exp(-\lambda Q_n-\lambda^2\sum_{i=2}^n D_i^2)$
is a nonnegative supermartingale starting at one, by $e^{-u-u^2}\le1-u$ for $|u|\le1/2$. This scalar inequality follows by differentiating $\log(1-u)+u+u^2$. At a downcrossing $Q_n\le-t$ the supermartingale is at least $\exp(\lambda t-\lambda^2 48^2N)$. Stopping at the first such crossing up to a finite horizon and then increasing the horizon gives
$$
 \Pr\{\exists n:Q_n\le-t\}\le \exp(-\lambda t+\lambda^2 48^2 N).
$$
Taking $\lambda=t/(2\cdot48^2 N)$ gives the exceptional probability in Theorem 1. This localization uses the same elementary exponential inequality as Section 5 of the vacancy paper cited above.

Initially $H_S(A_1)\ge-2$. For an upper bound on $H_S$, only the $t_y=3$ sites have positive $f$. Three times their number in $S$ is at most $4|U_n\cap S|+4J$ by edge counting, allowing all edges leaving $S$. Thus
$$
 H_S(A_n)\le8N-10|A_n\cap S|-\tfrac{20}{3}|U_n\cap S|+\tfrac43 J.
$$
Combining bounds and using $48+4/3<50$ proves (1). Local counts stabilize on a finite set, so the estimate includes infinity.

## 3. A polynomial cost for moving through a rectangle

We will repeatedly redirect a walk inside a box whose exterior may be changing between attachments. Routing along a single prescribed path of length proportional to $k$ at every attachment would give a much worse estimate than (2).

**Lemma.** In a rectangle of fresh sites with side counts $M,N\in[k,8k]$, a simple random walk from any one vertex visits any specified vertex before exiting with probability at least
$$
 \beta_k=2^{-6500}k^{-6}.
$$

**Proof.** Add holding probability $1/2$, which leaves the hitting probability unchanged. In coordinates starting at 1, the transition matrix killed on exiting has orthonormal eigenvectors
$$
 \psi_{ij}(x,y)=\frac{2\sin(i\pi x/(M+1))\sin(j\pi y/(N+1))}
                    {\sqrt{(M+1)(N+1)}}
$$
for $1\le i\le M,\ 1\le j\le N$, with eigenvalues
$$
 \lambda_{ij}=\frac{2+\cos(i\pi/(M+1))+\cos(j\pi/(N+1))}{4}.
$$
This follows by substitution with zero boundary conditions and the finite sine orthogonality relation (sum the cosine differences for products of sines). All eigenvalues are nonnegative. Write $\lambda=\lambda_{11}$. Using $1-\cos u\le u^2/2$ gives $\lambda\ge1-5/(2k^2)$. Also
$$
 \lambda-\lambda_{ij}\ge (i^2+j^2-2)/(162k^2).
$$
Indeed the cosine difference in the first coordinate is the product of two sines at angles $(i\pm1)\pi/(2(M+1))$ times two. Apply $\sin u\ge2u/\pi$ on $[0,\pi/2]$ and use $M+1,N+1\le9k$.

Take $l=648k^2$. In the spectral expansion of the killed $l$-step kernel between any two points, the total absolute contribution of all modes except $(1,1)$, divided by the leading term, is bounded by
$$
 \left(\sum_{i\ge1} i^2\,2^{-4(i^2-1)}\right)^2-1<\tfrac12 .
$$
Here $|\sin(iu)|\le i\sin u$ for $u\in[0,\pi]$, and $(\lambda_{ij}/\lambda)^l\le\exp[-l(\lambda-\lambda_{ij})]$. The sum is at most $(1-4/2^{12})^{-1}$ since $i^2\le4^{i-1}$ and $i^2-1\ge3(i-1)$ for $i\ge2$.

Finally $\lambda^l\ge e^{-3240}\ge2^{-6480}$ by $\log(1-u)\ge-2u$ for $0\le u\le1/2$, and $\psi_{11}\ge8/(9k)^3\ge1/(128 k^3)$ everywhere. Half the leading term suffices. Being at the target at time $l$ without having exited implies the required visit. $\square$

## 4. A local construction robust to outside growth

Translate and rotate coordinates as needed. Put
$$
 L=8k,\quad Q=[0,L]^2,\quad G=[-1,L+1]^2,\quad C=[3k,5k]^2.
$$
Write $P$ for $Q$ minus its four corners, $I=[1,L-1]^2$ and $D=[2,L-2]^2$. During the construction any attachment in $G\setminus P$ is harmless. Attachments outside $G$ are unrestricted. The only requirements will be on the order of attachments in $P$.

### 4.1 Order of attachments

The first attachment in $P$ is allowed anywhere. It lies on a noncorner side since $I$ has no neighbors outside $P$ and the initial aggregate misses $G$. Rotate so this is the bottom side. Grow the occupied interval on that side one site at a time, first to the left endpoint $(1,0)$ and then to the right endpoint $(L-1,0)$.

Once this base is complete, set $a=2k,\ b=h=6k$. Walk by unit steps along the following three segments in order.
$$
 (a,1),\ldots,(a,h)\quad\longrightarrow\quad
 (a+1,h),\ldots,(b,h)\quad\longrightarrow\quad
 (b,h-1),\ldots,(b,3).
$$
Each prescribed next site is unoccupied and adjacent to the aggregate. Throughout this order $C$ stays fresh. At the last step the boundary of $[a,b]\times[0,h]$ belongs to $B$. In particular the two missing sites $(b,1),(b,2)$ are neighbors of $(b,0),(b,3)$, respectively. From then on a walk from infinity cannot enter the interior before first hitting $B$, which only increases. Thus $C$ stays fresh forever, including its one-site clearance from the wall. If the order stalls indefinitely at an earlier prefix, $C$ also stays fresh.

Call an attachment in $G$ good if it lies outside $P$ or follows the prescribed order, including the unrestricted first choice. After completion declare all choices good. Up to and including completion there can be at most
$$
 |G\setminus P|+(L-1)+(16k-3)=56k+8\le60k \tag{6}
$$
good attachments in $G$ on a history following the order.

### 4.2 Communication inside the square

Consider any prefix after the first choice and before completion. We show that from every fresh site of $I$ one can get to a fresh neighbor of the prescribed next site by using at most four rectangles of the lemma and a bounded number of individual steps. The paths in this argument always stay in fresh sites until the desired attachment.

During the base stage all of $D$ is fresh. A fresh site of $I\setminus D$ enters $D$ in at most two steps. At an inner corner such as $(1,1)$, one can first move away from the bottom row to $(1,2)$, and similarly elsewhere. The inward neighbor of a prescribed base extension is fresh, since the base site itself has not been occupied. Outside $Q$ and at the four corners, occupied sites have distance at least two from $I$.

During the three segments the full bottom side blocks row 1 of $I$. The other three margins of $I$ are far from the segments, so again a fresh site in the margin enters $D$ within two steps. We use four fixed rectangles in $D$.
$$
\begin{aligned}
 E_L&=[2,a-2]\times[2,L-2],&
 E_T&=[2,L-2]\times[h+2,L-2],\\
 E_R&=[b+2,L-2]\times[2,L-2],&
 E_M&=[a+2,b-2]\times[2,h-2].
\end{aligned}
$$
All are fresh, with side counts between $k$ and $8k$. The first and third intersect the top rectangle. The segment $[b-2,b+2]\times\{2\}$ connects the middle rectangle to the right one in four steps. This segment stays fresh until the last prescribed step because the right leg stays at height at least 4 until then.

For completeness every fresh site of $D$ is at most three fresh steps from this union. Here are the cases, with $(i,j)$ denoting the site.

* At $j\ge h$ move up to the top rectangle if needed. No occupied segment extends above $h$.
* At $j\le h-2$ only the strips $|i-a|\le1$, $|i-b|\le1$ need attention. Move horizontally away from that leg to distance two, choosing either direction on its center line. Distance from the horizontal segment stays at least two.
* At $j=h-1$, if $i<a$ or $i>b$, move horizontally outward as needed. For $a\le i\le b$, freshness implies that the growing path has not reached $(i,h)$. Thus no right leg is present and the horizontal part, if any, ends strictly to the left of column $i$. If $i=a$ or $a+1$, first move right to column $a+2$, increasing the distance from the left leg. Now move down once. This step stays fresh because the left leg is at least two columns away and the horizontal segment is now two rows away. From column $b-1$ move left to $b-2$, and from column $b$ move right to $b+2$. The initial and final horizontal adjustments cannot both be needed.

A prescribed upward step has a fresh neighbor one step farther up. For a rightward step use the site one step farther right, and for a downward step use the site one step farther down, including $(b,2)$ at the last step. These neighbors belong to $D$.

Consequently two required locations in $I$ can be joined by using a simple path through the four rectangles, entering and leaving the union in at most five individual steps each and using at most four more for the connecting row. Within a rectangle we only ask to hit a chosen point before exit. The walk may wander freely there. The strong Markov property permits multiplication of these probabilities.

### 4.3 Diversion at the margin

For a prospective attachment $x\in P$ let $v\in U$ be its last predecessor. Then $v\in G$. If $v\in I$, the preceding routes apply. For other $v$ we either enter $I$ or obtain a good attachment in $G\setminus P$. The following checks are important because a walk arriving from behind an exposed side need not have direct access to the interior.

1. Suppose $v$ lies outside $Q$. Orient coordinates temporarily so $x=(i,0)$, $v=(i,-1)$, $1\le i<L$. The inward neighbor $(i,1)$ cannot be occupied. During base growth the only occupied noncorner sites are on the base. During the arch, a site one step inward from a side can be occupied only along the already completed base. Since $v$ is fresh, an occupied neighbor of $x$ is lateral, say $(i+1,0)$ or $(i-1,0)$. Step from $v$ to the site just outside that neighbor. It belongs to $B\cap(G\setminus P)$.
2. If $v$ is a corner, take $v=(0,0)$, $x=(1,0)$ by symmetry. The occupied neighbor of $x$ must be $(1,-1)$ or $(2,0)$ by the same inward-neighbor observation. Follow $(0,-1),(1,-1),(2,-1)$ only until the first hit of $B$. Such a hit occurs by the last site and is harmless.
3. If $v$ is on a noncorner side, try its inward neighbor. If this site is fresh, enter $I$. Otherwise the obstruction can only come from an occupied site on a perpendicular side next to a corner. Indeed the inward site is in $I$, the site $v$ itself is fresh, and during the arch no fresh site lies on the base. The arch is too far from the other three sides to obstruct this step. Up to symmetry the obstructed case is $v=(1,0)$ with $(0,1)$ occupied. Step to $(0,0)$, a harmless boundary site.

Whenever a prescribed step from a fresh site hits $B$, it hits $B\setminus A$ since fresh sites have no occupied neighbors. This proves the diversions regardless of the exterior configuration.

### 4.4 Probability comparison

At any unfinished valid prefix the next attachment law $\mu$ satisfies
$$
 \mu(\text{good sites in }G)\ge q_k\,\mu(G),\qquad
 q_k=2^{-26100}k^{-26}. \tag{7}
$$
Before the first choice all sites of $G$ are allowed. Otherwise start the walk far away and consider all fresh $v$ neighboring a possible attachment in $P$. From the first pre-absorption visit to each such $v$, the probability of a good attachment is at least
$\gamma=4^{-32}\beta_k^4$.
Indeed the diversions or the interior route and final step use at most four rectangle passages and fewer than 32 specified individual steps.

Let $g$ be the probability of a good attachment in $G$ from this starting point. For each such $v$, the probability of visiting it before absorption is at most $g/\gamma$ by the strong Markov property. Any attachment in $G$ that is not good has a predecessor on this list. Hence the probability of an attachment in $G$ is at most $g(1+|G|/\gamma)$. Since $|G|\le81k^2$, we have $\gamma/(1+|G|)\ge q_k$. Taking the starting point to infinity proves (7). This comparison does not condition an incoming path on its eventual destination.

## 5. Simultaneous protection of disjoint cores

For each guard independently supply a sequence of independent uniforms on $[0,1]$. At each growth step first choose which guard contains the new site, or the residual set, according to their harmonic masses using separate randomness. Within a chosen guard sample the conditional site law by its next unused uniform, listing good sites first for that guard whenever the order is still valid. Use separate randomness for the residual set. This realizes the exact DLA transition probabilities by successive conditioning. Only finitely many sites can be added at any step.

Mark each guard whose first $60k$ uniforms all lie below $q_k$. The marks are independent with probabilities (2). On a marked guard, (7) forces every required choice to be good by induction, regardless of the choices made elsewhere. With sufficiently many attachments in the guard the order completes by (6). If there are fewer, the untouched core remains fresh anyway. The construction extends verbatim to a fresh start from a finite aggregate missing the guards, using new independent randomness conditional on the history. This proves Theorem 2.

## 6. Density, radius and the size of vacant squares

### 6.1 A fixed scale

Tile the lattice by disjoint guards of side $8k+3$. In any deterministic $S$ use the $M$ complete guards inside $S$ that miss the seed. By Theorem 2 and the binomial lower-tail bound,
$$
 \Pr\left\{|U_\infty\cap S|<(2k+1)^2 p_k M/2\right\}
 \le \exp(-p_k M/8). \tag{8}
$$
For instance, for the sum of independent marks use the exponential moment at $-\log 2$ and $1-u\le e^{-u}$, with $\log 2<3/4$.

For $k=4$, the side counts are 35 and 9. For a disk of radius $r$ centered at the origin or a lattice square of side $r$, $M=N/1225+O(r)$ and $J=O(r)$, by bounding fixed-width boundary strips. Omitting the seed costs at most one guard. Equations (1) and (8) give
$$
 \frac{|A_\infty\cap S|}{N}\le
 \frac45-\frac23\frac{81p_4}{2\cdot1225}+O(1/r)+\frac{t}{10N}.
$$
Taking $t$ a sufficiently small fixed positive fraction of $N$ for each prescribed excess $\eta>0$, the probability of exceeding $d_*+\eta$ is at most $e^{-c_\eta N}$ for all sufficiently large $r$. The estimates are uniform in the location of a deterministic square. Summing over integer radii and using a countable sequence of excesses tending to zero proves the density bound almost surely. For squares the same conclusion holds simultaneously over all locations in $[-e^r,e^r]^2$ by a union bound. For disks use $N=\pi r^2+O(r)$, by unit-square comparison, and round up to extend to real radii.

Since $R_n\to\infty$ by counting and $n\le|A_\infty\cap\{|z|_2\le R_n\}|$, this proves (3). In particular it applies at random radii on a single probability-one event.

### 6.2 Growing scales

Use $k=k(m)$ in (4). As $m\to\infty$,
$$
 \frac{\log(1/p_k)}{\log m}
 =\frac{60k(26100\log 2+26\log k)}{\log m}
 \longrightarrow \frac{1560}{4000}<\frac12 .
$$
Hence $p_k\ge m^{-1/2}$ eventually. For any given square of side $m$, a tiling supplies at least $c m^2/k^2$ disjoint complete guards missing the seed, with $c>0$ absolute, for large $m$. The probability no core is permanently fresh is at most
$$
 \exp(-c m^{3/2}/k^2)\le\exp(-m^{4/3})
$$
eventually. Summation over $O(e^{2m})$ squares and then $m$ proves (4) by the first Borel–Cantelli lemma. Couplings for different $m$ need not agree. Each bound is on the same marginal law of DLA.

## 7. The scale estimate that would yield a power

Here is a sufficient condition that places the remaining gap in a single probability. For $k\ge4$ let $h(k)$ be the infimum, over all finite nonempty connected initial sets missing the guard of maximum-norm radius $4k+1$ centered at zero, of the probability of **never occupying** any site in the concentric core of radius $k$. Translation invariance permits any center. Theorem 2 proves $h(k)\ge p_k$.

Put $k_j=4\cdot 8^j$, $j\ge0$. If
$$
 \liminf_{m\to\infty}\frac1m\sum_{j=0}^{m-1} h(k_j)>0, \tag{9}
$$
then the conjectured lower bound follows. To see this, fix a distant site $z$ and take the largest $m$ with $4k_m+1<|z|_\infty$. Use concentric cores centered at $z$, starting at scale $m$ and descending. At the first entry into a core the new site is on its maximum-norm boundary, by nearest-neighbor growth. The entire smaller guard at scale $j-1$ is still untouched since $4k_{j-1}+1<k_j$. The Markov property at these successive entrance times thus gives
$$
 \Pr\{z\in A_\infty\}\le\prod_{j=0}^m(1-h(k_j)).
$$
Under (9) this is $O((1+|z|_\infty)^{-\delta})$ for some $0<\delta<1$, since $m=\log_8|z|_\infty+O(1)$. Summing in a disk gives expected mass $O(r^{2-\delta})$. Markov's inequality at dyadic radii with threshold $r^{2-\delta/2}$ gives summable probabilities. Monotonicity then bounds the mass almost surely by $O(r^{2-\delta/2})$ eventually, giving every radius exponent strictly below $1/(2-\delta/2)$.

The lower estimates (2) are summable along these scales. Inserting them into the product leaves a strictly positive limiting upper bound. The local occupation estimate is also a fixed fraction and cannot simply be multiplied over nested squares. Neither (9) nor the conjecture has been proved or disproved here.

## 8. Scope of the computation

The companion verifier checks the finite drift lists and simultaneous-loss bounds, rational inequalities used in the spectral and probability estimates, and finite geometric instances for $k=4,5,8$. It tests all base intervals and all proper arch prefixes at these scales. It checks the explicit approaches to the four rectangles, the open connecting row before closure and disconnection afterwards. Eight mutations are required to fail. These calculations audit the proof. The general geometry, probabilistic conditioning, limiting arguments and all-scale conclusions rely on the arguments above.
