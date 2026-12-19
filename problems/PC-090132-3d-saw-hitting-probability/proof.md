# Central hits of critical cubic-lattice self-avoiding walks

## Result and scope

This is a partial result for [PC-90132](https://github.com/OpenRSI-Foundation/physics-commons/issues/1681). Let $c_k$ count $k$-step self-avoiding walks from zero on $\mathbb Z^3$, let $`\mu=\lim_{k\to\infty}c_k^{1/k}`$ and write $z=1/\mu$ for the critical step weight. Set $R=L+1/2$ and $`D_L=\mathbb Z^3\cap\{|x|_2<R\}`$. Start at $(L+1)e_3$ and end at $(L+1)e_1$ or $-(L+1)e_3$. All walks are nearest-neighbour walks with distinct vertices. All intermediate vertices must belong to $D_L$. Use the sum of $z^{|\gamma|}$, with $|\gamma|$ the number of edges including the two exterior steps, and normalize separately for each endpoint pair. Let $H_L(\theta,r)$ be the resulting probability that at least one vertex $x$ satisfies $`|x|_2<rR`$, with $\theta=\pi/2$ for the first exit and $\pi$ for the second.

**Theorem.** There are absolute constants $C,L_0$ such that for $L\ge L_0$, for both exits, and **simultaneously for every** $`0<r\le 1/4`$,

```math
  F_L\le H_L(\theta,r)\le 1-F_L,\qquad
  F_L=\exp[-C\log L\,\log\log L].
```

The lower bound holds even for visiting the single vertex $0$. The upper bound uses paths staying outside the open ball of radius $R/4$. In particular

```math
 \sup_{0<r\le 1/4}\left|\log\frac{H_L(\pi/2,r)}{H_L(\pi,r)}\right|
 \le C\log L\,\log\log L.
```

Thus, for every $`\epsilon>0`$, the log ratio divided by $(\log L)^{1+\epsilon}$ tends to zero uniformly. Neither convergence of the unscaled ratio at fixed $r$ nor its proposed iterated limit $1/(2\sqrt 2)$ follows.

The main auxiliary result is a **polynomial** lower bound for critical bridges with prescribed axial displacement, zero lateral displacement and any fixed positive width-to-length ratio. We prove it by splitting at a largest drop across a level, removing two transverse span restrictions successively, then sliding two chains of bridges past one another. The extra $\log\log L$ in the theorem comes from approaching the curved boundary at the two prescribed poles.

## 1. Critical mass and bridges

The mass of a family is the sum of its step weights. Translations, reversals and signed coordinate permutations preserve weights. Unless otherwise specified paths are rooted at a specified starting vertex, generally $0$. We have $1/5\le z\le1$ since $1\le c_k\le 6\cdot5^{k-1}$ for $k\ge1$. Also $`c_{j+k}\le c_j c_k`$, so $c_k z^k\ge1$ by taking multiples of $k$ and using the defining limit of $\mu$. For any $`0<t<z`$ the series $\sum c_k t^k$ converges by the root test.

Fix coordinates $(X,Y,Z)$. A weak bridge of height $h\ge0$ starts at $X=0$, ends at $X=h$ and stays in $[0,h]$ in that coordinate. A positive bridge has $`X>0`$ after its start. A bridge strict at both ends has all internal heights strictly between $0$ and $h$, with $`h>0`$. Let $W(h)$ denote the weak mass, including the empty walk at height zero.

The positive mass of any fixed height $h\ge1$ is at most one. Indeed any number of such bridges concatenate injectively, with cuts recovered at the last visits to the successive heights $ih$. At step weight $`t<z`$ the powers of their mass are bounded by $\sum c_k t^k$. Take roots, then let $t$ increase to $z$. Prepending a positive axial step makes a weak bridge positive, so

```math
                         W(h)\le z^{-1}\le5.                 \tag{1}
```

Conversely,

```math
                         \sum_{h\ge1} W(h)=\infty.           \tag{2}
```

For if this sum were finite, walks strictly in $`X>0`$ after their start would have finite total mass. Cut at the last maximum, then the last minimum of the remainder, and continue alternating, stopping at the endpoint. The absolute height differences are positive and strictly decreasing, since each remainder strictly avoids the previous extreme level and the initial walk strictly avoids zero. Reflecting alternate pieces gives bridges. The total mass is bounded by $\prod_{h\ge1}(1+W(h))$. Weak half-space walks also have finite mass by prepending a step. Splitting any walk at its first minimum, reversing the first part and translating the minimum to zero injects into pairs of weak half-space walks, contradicting $\sum c_k z^k=\infty$.

### A bound for a turn

Consider walks in $0\le X\le h$, starting at the origin and ending at $X=b,\ Y=a$, for which the final $Y$ is a maximum. Here $0\le b\le h$ and $a\ge0$. There is no condition on the final $Z$. Their mass $A$ satisfies

```math
                 z A^2\le \sum_{i=0}^h W(i)^2\le25(h+1).   \tag{3}
```

Take an ordered pair, reflect the second in $Y=a+1/2$, translate in $Z$ to match the two final $Z$ coordinates, and join the first walk by one edge to the reversed transformed second. The two halves lie on disjoint sides. The joining edge is the only crossing of this plane, so the pair is recoverable by translating back to the prescribed root. The resulting walk starts and ends on $X=0$. Cutting at the first maximum $i$ of $X$ gives two weak bridges after reversing the second. This proves (3), also by finite truncation for infinite families. Reversing signs or translating a root is harmless.

## 2. Polynomial mass on every scale

For a large integer $n$, let $W_j(h)$ be the weak mass with $j$ of the two transverse coordinates required to have span (maximum minus minimum) at most $2n$. By symmetry the choice of the $j$ coordinates is immaterial. Thus $W_0=W$. We claim

```math
           \text{some } n\le h<2n\ \text{has}\ W_2(h)>h^{-20}. \tag{4}
```

**Extension in height.** Fix $`k>2`$. For sufficiently large $n$ depending only on $k$, if $W_j(h)\le h^{-k}$ for $`n\le h<2n`$, the same bound holds for every $h\ge n$.

To prove it, truncate at walk length $N$ and induct on $N$, simultaneously at every height. The base interval follows from the hypothesis. For $H\ge2n$ let $m=\lfloor H/2\rfloor$. Among all pairs of times $i\le l$ with $`X_i\ge m\ge X_l`$, maximize the drop $`X_i-X_l`$. Such pairs exist by unit steps, allowing equal times. Break ties deterministically. Put $`p=X_i,\ q=X_l`$. The maximum up to time $l$ is $p$, since a larger value would improve the pair. Likewise the minimum from $i$ onwards is $q$. Consequently the prefix, reversed middle and suffix give weak bridges of heights $p,p-q,H-q$, retaining all span restrictions. Both outer pieces are nonempty and strictly shorter than the original. A zero drop is allowed. Recording three translated pieces in this order suffices for recovery.

Use induction on the outer pieces and (1) on the middle. Both outer heights are at least $m\ge n$ and at least $H/3$. Thus the truncated mass at $H$ is at most

```math
             5(H+1)^2 (H/3)^{-2k}\le H^{-k}
```

for all such $H$ when $n$ is large. Removing the length cutoff proves the extension. Induction on length matters here since an outer height can equal $H$.

**Removing a span restriction.** Suppose $`j\in\{1,2\}`$ and $W_j(s)\le s^{-k}$ for every $s\ge n$, where $`k>7`$. For $`n\le h<2n`$, consider the extra walks in $W_{j-1}(h)$ whose newly free coordinate $Y$ has span $`s>2n`$. Cut at occurrences of its two extreme values in chronological order, fixing a deterministic choice. With a possible sign change the middle is a $Y$-bridge of height $s$. It still has $j$ controlled transverse spans, namely $X$ of span at most $h$ and the $j-1$ retained coordinates. Its mass after translation is at most $W_j(s)$.

Each tail, read from its outer end and with signs chosen appropriately, is covered by (3). There are at most $(s+1)(h+1)$ choices of $a,b$ for each tail. In particular each tail costs at most $C_1(s+1)^{5/2}$ in mass. All pieces are recorded by their step sequences, so there is no factor for the undetermined location of the final vertex. Including the two possible orders of the extremes gives

```math
 W_{j-1}(h)\le h^{-k}+C_2\sum_{s>2n}s^{5-k}
             \le h^{-k}+C_k n^{6-k}\le h^{-(k-7)}
```

for sufficiently large $n$.

If (4) fails, extend exponent 20, release one restriction, extend exponent 13, release the other, and extend exponent 6. This contradicts (2). All thresholds can be taken uniform in $n$.

## 3. An exact axial crossing

**Lemma.** For any fixed $`0<\eta<1`$, bridges strict at both ends from $0$ to $d e_1$, with $|Y|,|Z|\le\eta d$, have mass at least $(d+1)^{-C_\eta}$ for every integer $d\ge1$.

Here and below a polynomial lower bound means a bound by a fixed positive constant times an inverse power, with the constant absorbable by changing the exponent. We can discard bounded $d$ by using the straight walk. Choose a fixed integer $`K>1000/\eta`$ and set $n=\lfloor d/K\rfloor$. Take the family in (4) and prepend and append one positive axial step for strictness. Fix one transverse endpoint vector by pigeonholing among at most $(4n+1)^2$ choices. Join two independent members of this subfamily, reflecting the second in both transverse coordinates before translating it to the joint. This gives blocks of height

```math
               D=2(h+2)\le6n
```

with zero transverse displacement and transverse coordinates bounded by $4n$ in absolute value. The mass of blocks is inverse polynomial in $n$. Indeed only a polynomial fraction was lost, the four extra steps cost $z^4$, and the cut at the intermediate height is unique.

Write $T=\lfloor d/2\rfloor=MD+b$ with $`0\le b<D`$. For large $d$, $3\le M\le K$. We first produce bridges of height $T$ with transverse endpoint free. For $b=0$ concatenate $M$ blocks. For $`0<b<D`$ restrict all blocks to a common value $`Z_*`$ at the first visit to level $b$ relative to the block start. This costs at most another factor $8n+1$.

Continue in the case $`0<b<D`$. Take two ordered chains $P,Q$, each made of $M$ independent blocks, starting at $(0,0,0)$ and $`(b,0,Z_*)`$ respectively. Index blocks from 0. For each pair of vertices $u\in P,v\in Q$ having equal $X$ and $Z$, consider $Y(u)-Y(v)$. Each pair of same-index blocks admits such a comparison at $X=iD+b$. Under product weights normalized to probabilities, the maxima of the comparisons within same-index pairs are independent and identically distributed. With probability at least $1/3$, the maximum for index 1 is at least the maxima for indices $0$ and $M-1$, by exchangeability including ties.

On that event a global maximizing pair can be selected with

```math
                       D\le X(u)=X(v)\le b+(M-1)D.        \tag{5}
```

Indeed to the left of this interval only the first blocks can meet at a common height, and to its right only the last blocks can. The comparisons for index 1 lie inside. Choose a deterministic such maximizing pair. Translate $Q$ in $Y$ by one plus the global maximum difference. This makes the chains disjoint, with the selected vertices nearest neighbours. **Exchange the tails**, using the contact edge once in each of two separate outputs. Follow $P$ up to $u$, cross to the translated $v$ and follow the rest of the translated $Q$. Conversely follow the translated $Q$ up to $v$, cross back to $u$ and follow the rest of $P$.

The first output is strict at both ends from level $0$ to $T$. The other is a weak bridge from $b$ to $MD$. For the latter assertion the prefix of $Q$ used ends no later than the start of its last block, and the suffix of $P$ begins no earlier than the end of its first block, by (5) and strictness at block ends. Thus the prefix never exceeds $MD$ and the suffix never goes below $b$. The first output has transverse coordinates bounded by $12n+1$, since the slide is at most $8n+1$ in magnitude.

The product of output weights equals $z^2$ times the input product. The family of possible second outputs, translated to start at zero and counted without repetition, has mass at most 5 by (1). To recover inputs it suffices to record its start, the joining edge index in each output, and the slide. These data take polynomially many values since all sites are in a box of side $O_K(n)$ and vertices in each walk are distinct. Undo the exchange, reverse the slide and cut at block boundaries. Explicitly, if $`B_*`$ is the restricted block mass and $U$ the mass of distinct first outputs, then

```math
             z^2 B_*^{2M}/3\le 5\,U\,N_{\rm rec}
```

where $N_{\rm rec}$ bounds the number of possible records. Since $M$ is bounded in terms of $\eta$ and $N_{\rm rec}$ is polynomial, $U$ is bounded below by an inverse polynomial. This argument uses two actual output walks, avoiding any estimate on a free interior tail.

Finally fix a common transverse endpoint among the first outputs by another polynomial pigeonhole, and join two independent such outputs with opposite transverse displacements as in the block construction. Append a positive axial step if $d$ is odd. The transverse bound is $24n+2\le\eta d$ and the cuts are recoverable at the prescribed heights. This proves the lemma.

## 4. Entering the ball and making bends

We give details to ensure that all subsequent lower bounds count self-avoiding paths with the required external vertices. Put $a=\lfloor L/3\rfloor$ and take $L$ sufficiently large. Use $\eta=10^{-6}$ for straight segments throughout this section.

**Pole pieces.** At each chosen pole take the unique incoming step and work inward along the radius from lattice coordinate $L$ to $2a$. Measure depth $t$ from the site at $L$, so initially $t=0$. Repeatedly use the lemma for an axial step in depth of size

```math
             d_t=\min\{L-2a-t,\ \lfloor\sqrt{L(t+1)}\rfloor\}.
```

Here a step in depth is a whole bridge, with endpoints on the axis. For any vertex of that bridge the squared transverse distance from the axis is at most $2\eta^2 L(t+1)$, whereas

```math
 R^2-(L-t)^2=(t+1/2)(2L+1/2-t)\ge L(t+1)/2.
```

Thus all vertices after the exterior step lie in $D_L$. Successive pieces have disjoint axial interiors and meet only at their joints.

The number of bridges is $O(\log\log L)$. At every nonfinal update $t'$ we have $(t'+1)/L\ge\sqrt{(t+1)/L}$. After $j$ such updates the fraction is at least $L^{-1/2^j}$, which exceeds $1/2$ for $j=\lceil\log_2(\log L)\rceil+1$, beyond the target depth for large $L$. The product of the lower bounds is at least $\exp(-C_3\log L\log\log L)$ per pole piece. The axial joints are recoverable. Reverse the second pole piece when finishing a path.

**Bends.** For perpendicular signed coordinate directions $u,v$, set $s=\lfloor a/1000\rfloor$. There is a polynomial-mass family of bends, each with the same displacement $b_{uv}$, satisfying

```math
 \|b_{uv}\|_\infty\le s,\qquad b_{uv}\cdot u\ge s/2.
```

They stay in the sup-norm $s$-box about the start. The start is a minimum in direction $u$ and the end a maximum in direction $v$.

To see this take the exact crossing of axial displacement $su$. Cut at a maximum of the $v$ coordinate, taking the first occurrence. Read both parts from their respective outer endpoints and reflect the second in the $u$ coordinate relative to its own root. Both satisfy the stated supporting-plane conditions. Keep a part advancing at least $s/2$ and record which part was kept. The discarded part has mass at most a polynomial in $s$ by (3), summing $a,b$ there from 0 to $s$. The ordered pieces recover the input, so the kept parts have inverse-polynomial mass. Fix their displacement at another polynomial cost.

This bend has two useful properties. The incoming straight bridge contacts it only at its start, since that bridge is strict at its end. The outgoing straight bridge contacts it only at its end, by strictness at the outgoing start. The incoming and outgoing straight bridges themselves are separated in direction $u$ if the outgoing bridge has transverse radius less than $s/2$.

### Routes through the interior

The following waypoints are in units of $a$, with coordinates in the order $`(x_1,x_2,x_3)`$. The central part starts at the inner end of the first pole piece and finishes at the inner end of the second.

| Exit and event | Ordered waypoints |
| --- | --- |
| Antipodal hit | $(0,0,2),(0,0,-2)$ |
| Right-angle hit | $(0,0,2),(0,0,-1),(0,1,-1),(1,1,-1),(1,0,-1),(1,0,0),(2,0,0)$ |
| Antipodal avoidance | $(0,0,2),(0,0,1),(0,1,1),(1,1,1),(1,1,-1),(0,1,-1),(0,0,-1),(0,0,-2)$ |
| Right-angle avoidance | $(0,0,2),(0,0,1),(0,1,1),(1,1,1),(1,1,0),(1,0,0),(2,0,0)$ |

Use a straight axial bridge for each segment. In each hit route split the first segment at zero, using two axial bridges there to force a visit. Insert a bend between every two perpendicular segments. The displacements of the bends are fixed beforehand. To end at exactly the listed endpoint, cancel the sum of the bend displacements coordinate by coordinate. In each route with turns, adjust the length of **one** straight segment along each axis, adding the signed correction in that direction. For the right-angle hit use only segments strictly after the first listed segment, which still include all three axes. Thus the first segment still passes through zero. No correction is needed for the antipodal hit.

Here are the separation and size checks.

* There are at most six bends. Each correction has magnitude at most $6s$, and the cumulative displacement from completed corrections in any one coordinate is at most $6s$. All straight lengths are positive and at most $4a$. The accumulated shift from bends and corrections is at most $12s$ in sup norm. Along a straight segment the shifted axis interpolates between its shifted endpoints. Including transverse fluctuations, every straight path is within $a/50$ in sup norm of its listed segment. Each bend is within $a/50$ of its listed vertex. Also $`4\eta a<s/2`$ for large $a$, as required for separation across a turn.
* The listed segments form simple coordinate paths, as can be checked by splitting them into unit grid edges. Distinct nonincident segments have sup distance at least one in these units, since their coordinate intervals have integer endpoints. The same separation holds for a vertex and a nonincident segment, and between distinct vertices. The listed pole extensions continue along the axes from radius 2 outward, with the same separation from nonincident pieces. Their transverse fluctuations are at most $`\eta L<a/50`$. For incident pieces use the supporting-plane checks for bends, or strictness at a collinear joint, including the pole joints. These observations exclude all unintended intersections.
* The largest Euclidean norm on the listed central segments is at most $2a$ in lattice units, by the vertex list and convexity. Even with error $`\sqrt3\,a/50`$ this is below $R$. Every point on the avoidance routes has some coordinate of absolute value at least $a$ before perturbation. After perturbation the norm is at least $`49a/50>R/4`$ for large $L$, and the pole pieces have norm at least $2a$.

All choices of the pieces therefore concatenate. To bound multiplicity one may mark the finitely many central joints and the two ends of the pole pieces in the finished path. This costs at most a fixed power of $|D_L|+2=O(L^3)$. Inside each pole piece the prescribed axial levels already determine the cuts uniquely. The central pieces cost only a polynomial factor. We obtain the asserted lower mass $\exp(-C_4\log L\log\log L)$ for each of the four events **before normalization**.

## 5. Normalization and comparison

For either angle the total mass of all admissible walks is at most one. For a direct argument put $B=L+1$ and take directions $`d_0,d_1,\ldots`$ constant $e_3$ for the antipodal case and alternating $`e_3,e_1`$ for the right angle. Place copies of the domain at centers $c_1=0$, $`c_{j+1}=c_j+2B d_j`$, orienting the $j$-th walk by a signed permutation from $`c_j-Bd_{j-1}`$ to $`c_j+Bd_j`$. Closed balls of radius $B$ about consecutive centers touch at exactly the joint. Nonconsecutive balls are disjoint since even two successive increments have sum of norm at least $2\sqrt2 B$. Concatenation is injective. At weight $`t<z`$ all powers of the full mass are bounded by $\sum c_k t^k$ as in (1). Take roots and pass to $z$. Dividing each event mass by its own full mass thus preserves the lower bound. The hit and avoidance constructions give both inequalities of the theorem, and the ratio bound follows.

[Denis Bernard, Conjecture 1, Eq. (3.9), §§4.1–4.2 and 5, Appendices B.1 and B.3](https://arxiv.org/pdf/2612.14802v1) gives the conjectural angular law. The fixed embedding has the unique entrance used here. Table 2 fits a near-centre occupation exponent of $2.998\pm0.009$ in three dimensions, using angular bins and small lattice probes. The paper identifies the transfer from occupation to visiting as a scaling assumption. [Tom Kennedy, §§1–2](https://arxiv.org/pdf/1408.4787v2) concerns conformal predictions including boundary exit distributions. Neither calculation supplies the required two fixed-angle limits. The [proposal's finite check](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/76b73663d7a4dd39e91e9935baff14a4a267ef29/polymer.py) counts the $L=1$ paths with a singleton probe.

For a rigorous comparison, [Duminil-Copin and Hammond, §1.3 and §5, Eq. (5.2)](https://arxiv.org/pdf/1205.0401) sketch a lower bound $\exp(-\delta n)$ for every fixed $`\delta>0`$ at large dilation $n$ in a smooth domain for the full critical point-to-point partition sum. Here the bound is quantitative for these lattice balls, even with either of two additional path constraints. The half-space decomposition in §1 is the classical bridge method, also discussed in [Hutchcroft, §2](https://arxiv.org/pdf/1708.09460). The argument above needs no assumed exponents, continuum-limit input or numerical value of $\mu$. Its loss grows with $L$ and leaves open even order-one comparison of the hitting probabilities.

## Verification scope

The accompanying Python verifier performs exact finite checks of the decomposition, the corner pairing, the two-output slide, the four routes and the small-ball path counts. It also checks explicit sufficient inequalities for the induction and includes negative controls. These checks exercise the proof and do not certify the infinite-volume argument by computation.

### An exact finite comparison

At $L=1$ and $`0<r\le2/3`$ the probe consists of the origin only. For this size one can go beyond testing one fugacity. The ratio is strictly increasing in the step weight on $(0,1/3]$. In particular at the critical weight it belongs to

```math
 \left[\frac{1128901875}{1856259124},\ \frac{3520309}{4680732}\right].
```

This interval above $1/2$ concerns just this finite ball.

Here are the coefficients in increasing powers $4,6,8,10,12$ of a variable step weight $t$.

| Exit | Through zero | All |
| --- | --- | --- |
| Right | $1,6,21,48,50$ | $2,8,26,58,58$ |
| Opposite | $1,8,28,48,48$ | $1,12,36,56,56$ |

For a direct recurrence, root at the interior entry, with count one and visited set consisting of that vertex. At each state add its count to every extension by an unused neighbour among the 19 sites. At the interior target record the count, testing membership of zero, and stop that branch. A terminal set of size $j$ contributes to power $j+1$. This partitions all admissible walks by their final step and gives the table. As a check on the degree, the bipartition has only six sites on the parity class of both interior terminals, so at most ten interior edges are possible.

Write $P$ for the first through polynomial times the second total, and $Q$ for the second through polynomial times the first total. The ratio is $P/Q$. In $P'Q-PQ'$ the lowest nonzero term is $24t^{17}$, and the only negative coefficients are $-95552,-3114752,-4621568,-2641408$ at powers $35,37,39,41$. After division by $t^{17}$ their combined magnitude for $`0<t\le1/3`$ is less than one. Thus the derivative is positive. Since walks taking only positive coordinate steps give $c_k\ge3^k$, the critical weight lies in $[1/5,1/3]$. Substitution gives the displayed endpoints. The verifier recomputes the table both by direct enumeration and by reverse propagation with deletion.
