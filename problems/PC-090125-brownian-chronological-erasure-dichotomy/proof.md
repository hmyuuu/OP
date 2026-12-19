# PC-90125 — A zero–one law and the number of distinguishable chronological erasures

**Partial result.** Either almost surely there is exactly one image, or almost surely there are continuum many images. In the second case every neighborhood of every image contains a Cantor set of alternatives obtained by changing the arc only near the starting point. I do not determine which alternative holds.

There is a quantitative version. Using a specific sequence of Brownian cut times, let $K_\varepsilon$ count the intervening pieces on which one can make a binary choice visible at Euclidean resolution $\varepsilon$, even with arbitrary choices on the other pieces. There is a single unknown number $q\in[0,1]$, the probability of ambiguity on the first piece, such that

```math
\frac{K_\varepsilon}{\log\log(1/\varepsilon)}
\ \xrightarrow{\ \mathrm{law}\ }\ \frac{q}{3} E,
\qquad E\sim\mathrm{Exp}(1).
\tag{1}
```

All positive moments converge. If $q=0$, uniqueness holds. If $`q>0`$, there are at least $2^{K_\varepsilon}$ pairwise $\varepsilon$-separated erasures, and almost surely
$K_\varepsilon=(\log\log(1/\varepsilon))^{1+o(1)}$.
The count measures independent choices of pieces in the sense of free concatenation. It need not exhaust the metric entropy within each piece.

Sections 1–4 prove the Brownian results. Section 5 proves that even the Hausdorff closure of the image family is zero-dimensional in the topological sense, and recovers the closed set of retained times continuously from the image. Sections 6–7 address the small-prefix instability in the proposal. For a common random-walk suffix killed on exiting a disk of radius $n$, arbitrary changes in a fixed initial disk cause disagreement at macroscopic radii with probability at most $n^{-3/4+o(1)}$. The exponent is sharp even with matching starts. These last two results concern particular discrete couplings.

## 1. Setup, sources, and measurable events

Write $X$ for a continuous path with distinct endpoints on a compact time interval. Let $\mathcal A(X)$ be the set of compact images of continuous injective arcs $Y$ in the trace, oriented from the initial to the terminal point of $X$, for which
$`L_Y(u)=\max\{t:X(t)=Y(u)\}`$ is strictly increasing. This is invariant under increasing changes of time and homeomorphisms of the trace. We use the Hausdorff distance $d_H$ on images. Our random path $B$ runs from $0$ to its first exit time $\tau$ from the open unit disk $\mathbb D$.

For clarity about the input results, [Zhan, preprint §1 and Theorem 2.1](https://arxiv.org/pdf/1001.3189v1) ([published paper](https://doi.org/10.1007/s00220-011-1234-9)) gives the existence coupling in the orientation of the question. Equivalently, [Berestycki–Sauzedde, Theorem 1.5](https://arxiv.org/pdf/2602.04673v1) constructs this Brownian motion by attaching loops to an oriented simple arc at their first intersection along it. Subsequent loops avoid each earlier point, so the times at the ends of the attached loops, extended to the other arc points by the accumulated durations, give the last visits. Their Theorems 1.1–1.2 and §7 concern reconstruction and joint convergence. [Cai, Theorem 1.8](https://arxiv.org/pdf/2607.18070v2) characterizes a chordal probability law under independent decoration. [Cai–Croydon–Li–Shiraishi, Remark 1.8](https://arxiv.org/pdf/2612.24071) distinguishes the open pathwise problem. We only need almost sure nonemptiness from this literature.

We use the countable test in the [pinned proposal notes](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/0af2dde1825d357b0f8d0752e7ba2b134a649c45/erasure). Normalize both time intervals to $[0,1]$. The last time at which $X$ hits $Y[0,r]$ is upper semicontinuous in the pair with matching starts, by compactness. Require the hit to be at $Y(r)$ for every rational $r$. Given $`u<v`$, choose rational $`u<r<r_j<v`$ with $r_j\uparrow v$. Then $`L_Y(u)<L_Y(r)<L_Y(r_j)`$ by injectivity. Upper semicontinuity gives $`L_Y(v)\ge L_Y(r)>L_Y(u)`$. The converse is immediate. Injectivity is a countable collection of positive minimum-separation tests for parameter gaps at least $1/k$, and inclusion of compact traces is closed. Thus the witness relation is Borel. Existence of two witnesses with different images, or witnesses with strict distance inequalities as used below, is analytic by projection and measurable in the completion of any Borel probability. This argument works also with extra compact sets and subinterval endpoints as input. All random path events below use these completions. In particular no probability-one set is obtained by intersecting over candidate arcs.

## 2. Products at cuts and the probability of ambiguity

A clean cut at $s$ means that $X[0,s]$ and $X[s,T]$ intersect only at $X(s)$ and that point is visited only once. Every arc must pass through the cut, since removing the point separates the two remaining pieces relatively in the trace. Simplicity forces each part of the arc to stay in its own piece. All last visits within a part agree with the corresponding visits on the full path. Conversely any two such arcs concatenate, with increasing last visits. Thus restriction gives a bijection with the Cartesian product of the two sets of images.

The same holds at a decreasing sequence $`s_0=T>s_1>s_2>\cdots\downarrow0`$ of clean cuts, with factors $`\mathcal A(X|_{[s_i,s_{i-1}]})`$. Parametrize the chosen pieces on $[2^{-i},2^{1-i}]$ and use $X(0)$ at zero, assuming the initial point is visited only once. Continuity at zero follows from the shrinking diameters of $X[0,s_i]$. The product bijection is a homeomorphism in the product and Hausdorff topologies. Forward continuity follows by first discarding a uniformly small initial part. For the inverse, limits of points from one fixed piece stay on its compact trace, which meets the other pieces only at the common endpoints. Interior points of the limiting subarc can only be approximated by points from that piece, and endpoints are fixed. These two assertions give Hausdorff convergence of the restrictions by compactness.

For Brownian motion the initial point is polar after time zero, and the exit point is new. Simultaneously every cut defined by
$`B[0,s)\cap B(s,\tau]=\varnothing`$ is clean. Indeed a repeat at $`b>s`$ would give
$`B_s=B_b`$ with $`B[0,s)\cap B(s,b)=\varnothing`$, forbidden by [Gao–Li–Liu–Qian, Theorem 1.2](https://arxiv.org/pdf/2507.20324v2). A repeat before $s$ is excluded by the same theorem on the Brownian motions $`(B_{r-u}-B_r)_{0\le u\le r}`$ with rational $`s<r<\tau`$. We will always work on the single full-measure event of these assertions.

**The regeneration input.** Use [Cai–Xie, Definition 3.1, Lemma 3.5(ii) and Corollary 3.7, version 2](https://arxiv.org/pdf/2512.09683v2). We spell out exactly the one-step facts needed. Their $t_1$ is the largest cut time for which the outer boundary of the prefix is a simple loop, and $s_1$ is the last cut time preceding $t_1$. Put $s=s_1$. Write $U$ for the component containing zero of $\mathbb D\setminus B[s,\tau]$. This is the inside of their $\widetilde\ell_1$ (the separating part is $B[s,t_1]$, see also the proof of Lemma 3.5(ii)). Write $g:U\to\mathbb D$ for the conformal map taking $0$ to $0$ and the terminal access of the prefix to $1$. Then

* $`0<s<\tau`$ is a cut, $`B[0,s)`$ is in $U$, and the conformally mapped prefix, up to increasing time change, is independent of the outer piece $B|_{[s,\tau]}$ and has disk Brownian law pinned to exit at $1$.
* The conformal radius $R=|(g^{-1})'(0)|$ satisfies
  $`\mathbb P(R<r)\sim 3/\log|\log r|`$ as $r\downarrow0$.

A prefix with its endpoint included is mapped homeomorphically on its trace. In fact the mapped path is continuous up to the endpoint by the stated input, the extra boundary value cannot coincide with an interior value, and the continuous path onto its compact trace is a quotient map. The conformal radius is a function of the outer piece. One can read the component by polygonal connectivity off that trace and its conformal radius by exhaustion with interior polygonal domains containing zero. Equivalently the radius is the supremum of $|f'(0)|$ over polynomials with rational complex coefficients, $f(0)=0$, mapping the closed disk into the component. Schwarz's lemma gives the upper bound and approximation of a contracted inverse map gives equality. All these tests are measurable. We use the cut random variables of Cai–Xie, including their independence statement up to time change. No stopping-time property for the ordinary forward filtration is assumed.

Rotate the original disk path to exit at $1$ if desired. By rotational invariance this gives the pinned law. The cut rule is rotation invariant and the normalized inner path is unchanged by that rotation, hence the same one-step independence holds in the pinned law. Repeat the rule on each normalized inner path. In the original clock denote the successive cuts by $s_i$, using **our** $s_0=\tau$. At each step a cut of the prefix is also a cut of the full path by disjointness at the preceding cut. Let $U_0=\mathbb D$, and let $`F_i:\mathbb D\to U_i`$ undo the first $i$ normalizations, fixing zero, with $F_0$ the identity in the rotated coordinates. The $U_i$ are the components at zero after removal of $B[s_i,\tau]$, by taking components successively. Set

```math
R_i=|F_i'(0)|,\quad X_i=-\log(R_i/R_{i-1}),\quad
S_i=\sum_{j=1}^i X_j=-\log R_i,\qquad S_0=0.
```

Let $A_i$ indicate that the piece $`P_i=B|_{[s_i,s_{i-1}]}`$ has at least two chronological images. The pairs $`(X_i,A_i)`$ are iid. Indeed both quantities are functions of the outer piece in the current normalized disk, by the derivative chain rule and invariance of arcs. The residual normalized path is independent of it with the original pinned law. In particular

```math
\mathbb P(X_i>x)\sim 3/\log x,\qquad q:=\mathbb P(A_i=1).
\tag{2}
```

We allow arbitrary dependence **within** each pair.

Since $X_i\ge0$ and has positive probability of exceeding $1$, $R_i\to0$. Schwarz's lemma applied on the disk inscribed about zero gives $`\mathrm{dist}(0,\partial U_i)\le R_i`$. For $`R_i<1`$ the nearest boundary point belongs to $B[s_i,\tau]$. This forces $s_i\downarrow0$, since the path stays a positive distance from zero on every compact time interval away from zero. In particular this recursive construction needs no identification of the later indices with other cut-time enumerations.

Full-path existence and the product bijection make every factor nonempty almost surely. If $q=0$ every factor is a singleton. If $`q>0`$ the strong law gives asymptotic fraction $q$ of ambiguous factors. Beyond any finite number of factors we can choose two alternatives on each of infinitely many factors and keep the rest fixed. This embeds the Cantor space $`\{0,1\}^{\mathbb N}`$ continuously and injectively, hence homeomorphically, into the image family. One choice in each pair can be prescribed by any given arc. All changes can be confined to any prescribed neighborhood of zero. There are at most continuum many continuous maps on an interval, proving the stated cardinality dichotomy. In particular, **a positive probability of at most countably many images would suffice to prove almost sure uniqueness**.

## 3. Counting choices at Euclidean resolution

For each $i$, let $`O_i=B[0,s_i]\cup B[s_{i-1},\tau]`$. Count $i$ in $K_\varepsilon$ if there exist $C,D\in\mathcal A(P_i)$ and $z\in C$ such that

```math
\mathrm{dist}(z,D\cup O_i)>\varepsilon.
\tag{3}
```

This is a Euclidean condition in the original disk. A pair of different compact arc images always has such a witness for some $`\varepsilon>0`$, since only their endpoints can be on $O_i$. For fixed $\varepsilon$ the count is finite by continuity at zero. Choosing a witnessing pair on every counted piece gives the asserted packing, since at any coordinate of disagreement the witness is separated from the entire other image.

**Number of pieces before a radius threshold.** Write $`N(t)=\#\{i\ge1:S_{i-1}\le t\}`$, so $N(t)$ includes the crossing step. For $m\ge1$,

```math
(1-\mathbb P(X_1>t/m))^m
\ \le\ \mathbb P(N(t)>m)=\mathbb P(S_m\le t)
\ \le\ (1-\mathbb P(X_1>t))^m .
\tag{4}
```

Taking $m=\lfloor x\log t\rfloor$, $`x>0`$, yields $N(t)/\log t\Rightarrow E/3$ by (2). The upper bound gives exponential tails on this scale and hence convergence of all positive moments. By the ordinary strong law evaluated on the same sample at $N(t)\to\infty$,

```math
M(t):=\sum_{i\le N(t)} A_i,\qquad M(t)/\log t\Rightarrow qE/3.
\tag{5}
```

**Lower comparison.** In the normalized disk just before step $i$, let $D_i(d)$ be the indicator of (3) in those coordinates, at distance $d\in(0,1)$, replacing $O_i$ by the union of the normalized inner prefix and the entire unit circle. By regeneration it has mean $q_d$ independent of $i$, and it is independent of $S_{i-1}$. We have $`D_i(d)\le A_i`$ and $q_d\uparrow q$ as $d\downarrow0$. Indeed a point of difference is interior to the disk and off the compact inner prefix. We do not assume the indicators $D_i(d)$ are independent of each other.

For a witnessing point $z$ in normalized coordinates, $1-|z|\ge d$. By the [Koebe distortion and quarter theorems](https://arxiv.org/pdf/1203.0190#page=11), $`|F_{i-1}'(z)|\ge d R_{i-1}/8`$, and the image of the open $d$-disk at $z$ contains a disk of radius $d^2R_{i-1}/32$. The latter is contained in $U_{i-1}$, avoids the entire outer trace, and misses the transformed competing piece and inner prefix. Thus $i$ counts whenever $D_i(d)=1$ and $`\varepsilon<d^2 R_{i-1}/32`$.

Put $h=\log(1/\varepsilon)$ and $L=\log h$. For fixed $d$ and large $h$, all such indices through $N(h/2)$ count. The expected number missed relative to $M(h/2)$ is bounded by

```math
\mathbb E\sum_i {\bf1}_{\{S_{i-1}\le h/2\}}\,(A_i-D_i(d))
=(q-q_d)\mathbb E N(h/2).
\tag{6}
```

**Upper comparison.** Any counted piece has diameter greater than $\varepsilon$. Thus the prefix through $s_{i-1}$ has reached radius $\varepsilon/2$. If $`S_{i-1}>t>h+\log 2`$, the remaining trace subsequently gets within $e^{-t}$ of zero by the conformal radius bound. Writing $H$ for this return after the first hit of radius $\varepsilon/2$, we obtain

```math
\mathbb P(K_\varepsilon>M(t))\le \mathbb P(H)\le\frac{h+\log 2}{t}
\tag{7}
```

by the ordinary annulus hitting formula (optional stopping of $\log|B|$).

Take $t=hL^2$ in (7). Both $\log t$ and $\log(h/2)$ are asymptotic to $L$. In (6) use Markov's inequality at any fixed positive multiple of $L$, then let $d\downarrow0$. The two comparisons with (5) give (1) at every continuity point.

For moments take $m=\lfloor xL\rfloor$ with $x\ge1$, $L\ge2$ and $t=(h+\log 2)e^{\sqrt x}$. Equations (4) and (7) give, with absolute constants for sufficiently large $h$,

```math
\mathbb P(K_\varepsilon>xL)
\le e^{-\sqrt x}+\exp\{-c xL/(L+\sqrt x)\}
\le C e^{-c'\sqrt x}.
```

This proves convergence of all positive moments, in particular $\mathbb E K_\varepsilon/L\to q/3$.

## 4. Almost sure growth and a one-sided probability bound

Suppose $`q>0`$. It is useful to make a test for (3) using only finitely many successive outer pieces. In a fresh normalized disk take the first $k$ pieces. In testing the first one, replace the inner prefix by the union of the traces of pieces $2,\ldots,k$ and $\overline U_k$, and again include the unit circle. Call a success at margin $d$ a good block. This test involves only the outer block, since $U_k$ is the zero component left by its trace. In particular, tests on successive disjoint blocks in their respective starting coordinates are iid, by iterated one-step independence. To justify this fully, the outer pieces in a block can be reconstructed from their separately normalized versions by composing the inverse maps. These maps are determined by the removed paths. Here are details on the boundary point in that assertion.

The removed path starts at $B_s$, never returns to it, and ends on the unit circle. Its trace together with the unit circle is a locally connected continuum. The inverse Riemann map onto the component at zero extends continuously to the closed disk by the locally connected boundary theorem (see [Virág, §2, Remark 7](https://arxiv.org/pdf/math/0305163v1)). There is only one boundary preimage of $B_s$. Otherwise the image of a chord joining two such preimages is a Jordan curve through $B_s$ with the rest in $U$. Each of its two sides must contain another boundary value, by considering the two half-disks and using that a nonconstant analytic map continuous up to a boundary arc cannot be constant on the arc (Schwarz reflection). This contradicts connectedness of the removed trace together with the unit circle after deleting $B_s$. Thus the normalization is fixed by the outer piece alone. Measurability can also be seen by first using positive derivative at zero. This inverse map is the unique normalized extremizer of the derivative bound in Section 2 and is a locally uniform limit of near-maximizing rational polynomials selected from an enumeration. Normal families give convergence, since a nonconstant subsequential limit omits each point of the complement by Hurwitz's theorem, and Schwarz's lemma gives uniqueness. Radial limits and the unique preimage then determine the required rotation measurably (approximate the preimage on finite circle grids). This proves the block independence without any independence claim about $D_i(d)$ across different $i$.

Some fixed $k,d$ have positive success probability $p$. Indeed $\overline U_k$ shrinks to zero in Euclidean diameter. In the one-step construction the separating part $B[s,t_1]$ surrounds zero, so the domain is contained in the filled trace of the prefix through $t_1$. At each subsequent step its corresponding separating trace is a subset of $B[0,s_{k-1}]$ in the original coordinates. A compact separator in the interior of a simply connected domain that encloses zero still encloses it after a conformal embedding, by invariance of the bounded complementary components (or by mapping a surrounding Jordan curve inside the domain). Thus $\overline U_k$ is contained in the disk of radius $`\sup_{u\le s_{k-1}}|B_u|`$ for $k\ge2$. On $A_1=1$ a witnessing point is off the inner trace, off the second image, away from zero and off the unit circle. Hence a countable union over $k$ and positive rational $d$ of good-block events contains $A_1=1$.

Write $J$ for the index of the first good block. For sufficiently large $h$, the same distortion bound proves (3) on the first piece of block $J$ whenever $S_{(J-1)k}\le h/2$. Consequently

```math
\mathbb P(K_\varepsilon=0)\le
\mathbb P(S_{(J-1)k}>h/2)=O(1/L).
\tag{8}
```

For the last estimate discard $`J>\lceil L\rceil`$ at exponentially small cost. Otherwise one of the increments before the first success must exceed $h/(2k\lceil L\rceil)$ for that sum to exceed $h/2$. The probability of any such increment through block $J$ is at most
$`\sum_{j\ge1}(1-p)^{j-1} k\,\mathbb P(X_1>h/(2k\lceil L\rceil))`$
by independence from the **preceding** blocks. This is $O(1/L)$ by (2).

For the almost sure claim take $L=2^j$, $h=e^L$ and $`0<\eta<1`$. The moment tail bound in Section 3 makes $`K_\varepsilon>L^{1+\eta}`$ summably unlikely. For $m=\lfloor L^{1-\eta}\rfloor$,

```math
\mathbb P(S_{km}>h/2)\le km\,\mathbb P(X_1>h/(2km))=O(L^{-\eta}),
```

also summable over $j$. By the strong law, at least $pm/2$ of the first $m$ blocks are eventually good, so these choices are all visible. Borel–Cantelli, monotonicity of $K_\varepsilon$ as the resolution decreases, and a countable sequence $\eta\downarrow0$ prove the claim.

## 5. Topology and recovery of the retained times

The following statement holds whichever value $q$ takes. With probability one the Hausdorff closure of $\mathcal A(B)$ is a compact zero-dimensional space (it has a basis of relatively clopen sets). The map

```math
C\ \longmapsto\ K_C=\overline{\{L_Y(u):0\le u\le1\}},\qquad C=Y[0,1],
\tag{9}
```

extends to a homeomorphism of that closure onto the closure of the retained sets in the Hausdorff metric on compact subsets of $[0,\tau]$. In particular if $`q>0`$ the **closure** is homeomorphic to Cantor space and the actual image family is a dense $G_\delta$ in it. The assertion about the closure does not assume that every limiting image is chronological.

### Times visible from the origin

For $`0<t\le\tau`$ include $t$ in $H$ if $B_t$ is on the boundary of the component of $\mathbb C\setminus B[t,\tau]$ containing zero. Include $0$ as well. This is a closed set. Indeed if the component has closure at positive distance from $B_t$, deleting the short piece $`B[t,t+\delta)`$ cannot open it up, because its whole boundary remains in the later trace. Adding an earlier piece can only shrink the component. Continuity gives a neighborhood of $t$ still excluded. Almost surely $H$ has empty interior. For each deterministic rational $`t>0`$ the increments immediately after $t$ surround their starting point at arbitrarily small scales. For example Brownian motion has positive probability to follow a tube around a circle with a transversal self-crossing closing a turn around its start (use two crossings of a rectangle in perpendicular directions and the Brownian full-support property). By scaling the probability of surrounding by time $u$ is bounded below uniformly in $`u>0`$, so the germ zero–one law gives the assertion. Apply this to countably many $`t<\tau`$, with the surrounds small enough to exclude the origin from their inside.

Write

```math
D_2=\{B_t:t\in H,\ \exists v\in(t,\tau]\text{ with }B_v=B_t\}.
```

Simultaneously,

```math
\dim_H D_2\le 2-\xi(3)=\frac{13+\sqrt{73}}{24}<1,
\qquad
\#\{v\in[t,\tau]:B_v=B_t\}\le 2\quad(t\in H).
\tag{10}
```

Here $\dim_H$ denotes Hausdorff dimension. To prove these claims, reverse the Brownian motion on every deterministic rational horizon $r$ and translate it by $-B_r$. For a proposed double or triple choose $r$ strictly between its last specified visit and $\tau$ (a repeat at $\tau$ is impossible). In the reversed segment through the earliest specified visit, the point lies on the boundary of the component containing the translated origin $-B_r$. Taking a shorter suffix than $[t,\tau]$ preserves that boundary property because the component grows and the point is still removed. Pick a pole with rational coordinates inside this open component and apply $z\mapsto1/(z-\mathrm{pole})$. This takes the relevant component to the unbounded one, so the image is a pioneer double or triple point, meaning that it is on the outer frontier at the last of the specified reversed visits. For each fixed horizon and nonzero rational pole the transformed motion is Brownian up to a time change by conformal invariance (points are polar, and one may stop and extend). The inversion is locally bi-Lipschitz off its pole. These countably many choices suffice. [Gao–Li–Liu–Qian, Theorem 1.1](https://arxiv.org/pdf/2507.20324v2) excludes pioneer triples.

For completeness, the pioneer-double upper bound indicated at the end of §2 of [Kiefer–Mörters](https://arxiv.org/pdf/0808.0425) follows from their Lemma 3.6 and formula (2.2). Localize to points in a bounded box more than $4\delta$ from the start with an excursion farther than $4\delta$ from the point between visits, using countably many $`\delta>0`$. Cover the box by $O(r^{-2})$ disks of radius $r/2$, $r=\delta e^{-n}$. Around the center of any disk containing such a point, record these successive radial passages, taking the first indicated hits in order.

1. Go in from radius $\delta$ to $r$.
2. After hitting $r/2$, go out from $r$ to $\delta$.
3. After hitting $2\delta$, go in from $\delta$ to $r$.

All three occur by the second visit. Each starting distribution, conditionally on the preceding recorded passages, is bounded by three times uniform by the circle Poisson kernel from radius ratio at least two (invert for an inward hit). Thus the joint law is bounded by $27$ times that of the three independent passages with uniform starts. Their union cannot disconnect the inner circle from infinity because the frontier point inside is approached from the unbounded component. Lemma 3.6 bounds this probability by $C(r/\delta)^{\xi(3)}$ with $\xi(k)=((\sqrt{24k+1}-1)^2-4)/48$. The expected sum of the $s$-powers of the covering diameters is summable over $n$ for every $`s>2-\xi(3)`$. This proves (10) by countable localization.

### Compact sets of possible clocks

The function $L_Y$ is increasing and right continuous by upper semicontinuity. Its endpoints are $0,\tau$. At a jump $`a=L_Y(u-)<b=L_Y(u)`$, continuity gives $`B_a=B_b=Y(u)`$. The earlier arc $`Y[0,u)`$ avoids $B[a,\tau]$ since for every $`w<u`$ there is a parameter strictly between $w$ and $u$. Thus $a,b\in H$, and the same argument at continuous points places all retained times in $H$. In particular **every erased open interval avoids its own base**, by (10), and the union of all jump bases of all candidates has dimension at most $(13+\sqrt{73})/24$.

Consider the space $\mathcal K$ of compact subsets $K\subset H$ containing $0,\tau$ such that the two endpoints of every complementary interval have equal $B$-values. It contains the sets in (9), since the gaps are precisely the jumps. It is compact. Indeed for $K_j\to K$ each interior point of a gap of $K$ lies eventually in gaps of $K_j$ whose endpoints converge to the endpoints of that gap. The equality passes to the limit. The hyperspace of nonempty compact subsets of $H$ has a clopen basis obtained by recording which pieces of a finite clopen partition of $H$ are hit. Such partitions of arbitrarily small mesh exist by cutting at points outside the closed nowhere dense set $H$.

For $K\in\mathcal K$ set $`f_K(t)=B_t`$ on $K$ and fill each gap constantly. This is continuous and has modulus of continuity bounded by that of $B$, by using the inward gap endpoints for any pair of times in different gaps. If $K_j\to K$, then $`f_{K_j}\to f_K`$ uniformly, by the gap convergence just proved and approximation of each $t\in K$ by points of $K_j$, followed by equicontinuity.

We claim $K\mapsto B[K]$ is injective on **all** of $\mathcal K$. If $B[K]=B[K']$, points of $K\setminus K'$ have values also attained at a different time of $K'$, hence in $D_2$ by using the earlier time. The same holds with the roles exchanged. On each open gap of $K\cap K'$, the range of $f_K$ is contained in $D_2$ together with at most countably many constant gap values. This set has dimension less than one, so a continuous image of an interval in it must be a point (project onto a line through two proposed distinct values). The same holds for $f_{K'}$. They agree on $K\cap K'$ and hence everywhere. Finally the maximal nontrivial constant intervals of $f_K$ are precisely the closed gaps of $K$. Their endpoints must lie in $K$ by maximality and a third retained time inside would contradict (10). This recovers $K$.

The continuous injection from a compact space into the Hausdorff hyperspace is a homeomorphism onto its image. Restriction to closures proves (9). If $`q>0`$ the product argument gives no isolated points, also in the closure, yielding the Cantor characterization by the standard compact metrizable zero-dimensional perfect-space theorem.

For the $G_\delta$ assertion impose on $K\in\mathcal K$ the condition

```math
u\in K,\quad u\le v,\quad B_u=B_v
\quad\Longrightarrow\quad
\mathrm{diam} f_K([u,v])=0.
\tag{11}
```

A violation with diameter at least $1/n$ is closed by compactness in $(u,v)$ and uniform convergence. For an actual clock (11) follows from the definition of the last visit, including left endpoints of jumps. Conversely if $f_K$ takes a value at two times, use the left endpoint of the first plateau and the right endpoint of the second (or the times themselves if not on plateaux). They belong to $K$, and (11) forces the whole interval to be constant. Collapsing these interval fibers therefore gives a continuous injection from an ordered interval. Explicitly, the ordered quotient is compact, connected, separable and nontrivial, and has no adjacent elements by connectedness, hence is order-homeomorphic to $[0,1]$ by identifying a countable order-dense subset of its interior with the interior rationals and extending by cuts. The last visit of each value of $f_K$ is the right endpoint of its fiber by (11). These visits are strictly ordered. Its image is $B[K]$, proving sufficiency and the assertion about the actual family.

## 6. A common random-walk suffix is stable to arbitrary changes of a small prefix

This addresses the type of perturbation used in the [proposal's deterministic example](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/0af2dde1825d357b0f8d0752e7ba2b134a649c45/erasure). The probability model here gives a **fresh simple random walk** as common suffix. The replacement prefixes may even be chosen after seeing the suffix.

Let $`D_r=\{x\in\mathbb Z^2:|x|<r\}`$. Let $W$ be simple random walk from $0$ until its first step outside $D_n$. For $`2\le r<R\le n`$, allow **all** finite nearest-neighbor prefixes inside $D_r$ ending at zero, including the trivial prefix. Write $\mathrm{LE}$ for chronological vertex erasure. For each $\eta\in(0,3/4)$ there is a finite $C_\eta$, uniform in $n,r,R$, such that

```math
\mathbb P\left(\begin{array}{c}
\text{two resulting erasures have different}\\
\text{vertex sets outside }D_R
\end{array}\right)
\ \le\ C_\eta (r/R)^{3/4-\eta}.
\tag{12}
```

In fact, except on an event of probability at most the right side, all share a final path, and the portions preceding it stay in $D_R$. Thus for $r=o(n)$, the diameter in Hausdorff distance of all resulting interpolated images divided by $n$ tends to zero in probability. Section 7 proves that $3/4$ is optimal as a power in (12), already with $r$ fixed.

### A tree comparison

For a finite walk the edge going out of each visited vertex other than the terminal one, on its last departure, gives a tree directed toward the endpoint. Following the arrows strictly increases departure times. From any vertex of the walk these arrows give the erasure of the suffix from **any** occurrence of that vertex. For a prefixed walk first erase the prefix. Follow this simple prefix until its first vertex in the suffix trace, which exists since zero is in both. From there follow the last-exit tree of the suffix. This follows directly from the last-visit algorithm.

The last-exit tree of $W$ can be coupled as an undirected subtree of the full-plane uniform spanning tree $\mathcal U$. Indeed on a large finite square containing the exit neighborhood run the network walk from zero and stop at its first hit of the exterior of $D_n$. By [Hu–Lyons–Tang, equations (2.4)–(2.5) and Proposition 2.6](https://arxiv.org/pdf/1907.10196) the stopped tree has the same law as the first-entrance tree at that stop. Continue the first-entrance construction to cover the square, giving a uniform spanning tree by Aldous–Broder. Pass to the full-plane limit, or couple by compactness in the edge indicators. The stopped tree takes only finitely many values for each $n$. For the full-plane tree and Wilson construction see [Barlow–Croydon–Kumagai, §2](https://arxiv.org/pdf/1407.5162) and [Barlow–Masson, §2](https://arxiv.org/pdf/0912.4765). One can also take this limit directly on a finite set of vertices by Wilson's algorithm rooted at $0$, since each of the finitely many walks hits the existing tree almost surely by recurrence. The probability that any one exits the approximating square first tends to zero.

If all tree paths from vertices in $D_r$ to zero are inside $D_R$, all entry vertices from the prefixes are joined there. Their paths toward the common terminal point in the stopped tree coalesce inside $D_R$, since the whole minimal subtree joining them is there. This gives the asserted stronger conclusion on a single event.

### The required full-plane estimate

First fix $w\in D_{2r}$ and consider the path joining $0$ and $w$ in $\mathcal U$. Assume $R/r$ large, and put $N=\lfloor R/2\rfloor$. The probability the path leaves $D_R$ is at most the probability that in the tree on $D_N$ with the exterior wired to a single root the two vertices are disconnected after deleting the root. Indeed disconnection in the internal edges is a decreasing event. In a large finite square condition on all edges of a fixed tree spanning the exterior of $D_N$ being present. This contracts the exterior, and decreases the other edges stochastically by [Benoist–Dubédat, Lemma 3.1](https://arxiv.org/pdf/1405.7880), applied to that fixed edge set and averaged over its original intersection with the random tree. The exterior in the square is connected. Passing to the limit gives the comparison.

In Wilson's construction of the wired tree take first the walk from $0$ to the root, with erasure $\gamma$, remembering its actual lattice exit vertex. Next run an independent walk from $w$. Disconnection requires that the latter exit $D_N$ without hitting any interior vertex of $\gamma$. To estimate this, use [Barlow–Masson, Proposition 2.4, Definition 3.8 and Lemma 3.12](https://arxiv.org/pdf/0910.5015). Set $m=\max(\lceil 10r\rceil,N_0(\eta/2))$ with the lower cutoff of that lemma, supposing $`N>2m`$ (otherwise enlarge the constant in (12)). Keep only the terminal portion of $\gamma$ from its last vertex in $D_m$ onward. It lies outside $D_{m-1}$. Conditional on $\gamma$, the probability of avoiding that portion through and including exit is harmonic inside $D_{m-1}$. By the discrete Harnack inequality its value at $w$ is at most a constant times its value at $0$. Averaging gives an upper bound $`C\,\mathrm{Es}(m,N)`$ for this avoidance probability. Disregarding a possible coincidence at the final exit vertex costs at most $C/N$. Indeed the probability of exiting at any specified outer neighbor from zero is at most the sum of killed Green functions at its inner neighbors, each $O(1/N)$ by the potential kernel formula. Harnack transfers this estimate to $w$.

For reference, the potential kernel facts used here and below are
$a(x)=(2/\pi)\log|x|+c_0+O(|x|^{-2})$ at large $|x|$, $a(0)=0$, and
$`G_D(x,y)=\mathbb E_x a(W_{\sigma_D}-y)-a(x-y)`$ for exit time $\sigma_D$ from a finite set. See [Lawler–Limic, Chapter 4](https://doi.org/10.1017/CBO9780511750854). In the above application use $`G_{D_N}(x,0)=G_{D_N}(0,x)`$.

Lemma 3.12 therefore gives the uniform fixed-vertex bound

```math
\mathbb P\{\mathcal U(0,w)\not\subset D_R\}
\le C_\eta(r/R)^{3/4-\eta/2}.
\tag{13}
```

To pass to **every** vertex, root Wilson's algorithm at zero and connect a deterministic $\delta(2r)$-net of $D_{2r}$ with at most $C\delta^{-2}$ vertices. Such a net follows by packing, or take every vertex if the mesh is smaller than a lattice step. The resulting finite subtree is the union of the paths of the net vertices to zero. With failure probability at most $C_\eta\delta^{-2}(r/R)^{3/4-\eta/2}$ it is inside $D_R$ by (13). Given the subtree, the remaining Wilson walks have the law in [Barlow–Croydon–Kumagai, Lemma 2.3](https://arxiv.org/pdf/1407.5162). That filling estimate at radius $2r$ gives failure probability at most $C\exp(-c\delta^{-1/3})$ for all the paths from $D_r$ to the subtree to stay in $D_{2r}$. Choosing $\delta=(1+C_0\log(R/r))^{-3}$ with sufficiently large $C_0$ and absorbing the logarithmic factor proves (12). Radius rounding or the open/closed ball convention in the filling estimate can equally be handled by using $3r$ in place of $2r$ throughout the net argument.

## 7. A sharp exponent for one initial edge

Let $a=0$, $b=(1,0)$ and compare $\mathrm{LE}(W)$ with $`\mathrm{LE}((b,a)*W)`$, concatenating at $a$. We first handle neighboring starts and then deduce sharpness with identical starts.

When $b$ is unvisited the only difference is the first edge. On visiting $b$ let $P$ be the simple path from $a$ to $b$ joining the two arms before their common suffix, with the arm from $b$ traversed backwards. In any finite connected undirected network with distinct $a,b$ and a killing vertex $\partial$, the following is an equality of **subprobabilities**, for all sets of paths $F$.

```math
\mathbb P_a(T_b<T_\partial,\ P\in F)
=\mathbb P_a(T_b<T_\partial,\ \mathrm{LE}(W[0,T_b])\in F).
\tag{14}
```

Here $P$ is defined on the left by following the final last-exit tree from both visited vertices. Adjacency is needed only for the one-edge interpretation.

Indeed [Hu–Lyons–Tang, (2.5)](https://arxiv.org/pdf/1907.10196) replaces the final last-exit tree by the first-entrance tree in law, preserving the event that $b$ is present. The first-entrance path from $a$ to $b$ is fixed by the first hit of $b$. Apply the same identity at $`T_b\wedge T_\partial`$, where the tree reveals which target was hit. The path in the resulting last-exit tree on hitting $b$ is the right-hand erasure. Equivalently Wilson's algorithm with the two targets wired gives the rooted-forest computation in the verifier. In general the unconditioned spanning-tree path to $b$ has different weights.

For the square lattice with killing at exit from $D_n$, write $F_n$ for the event that these two vertex images differ outside $D_{n/40}$. Then

```math
\mathbb P(F_n)= n^{-3/4+o(1)} .
\tag{15}
```

The upper bound is (12). We prove the lower bound for exact vertex disagreement.

Give every finite walk from $a$ to $b$ inside $D_n$ weight $4^{-\mathrm{length}}$, allowing earlier visits to $b$. For any simple path $\lambda$ from $a$ to $b$, the weight of walks erasing to $\lambda$ is $`G_{D_n}(b,b)`$ times the probability of first hitting $b$ before exit with that erasure. To verify this, decompose at successive last departures along $\lambda$. At each vertex the returning part of the walk contributes the diagonal Green function with all preceding vertices removed. Multiply by $1/4$ for each next edge. The Green factors telescope by the cofactor formula for $(I-P_D)^{-1}$, where $P_D$ is the killed transition matrix. Their product for unrestricted endpoints is
$`\det(I-P_{D_n\setminus\lambda})/\det(I-P_{D_n})`$.
For first hit of $b$, work with $b$ removed from the outset and omit its returning part. The numerator is unchanged and the denominator is $`\det(I-P_{D_n\setminus\{b\}})`$. The claimed ratio follows. Also $`G_{D_n}(b,b)=O(\log n)`$.

Set $l=\lfloor n/8\rfloor$. Run a walk from $a$ to its first exit $z$ from $D_l$, and let $\alpha$ be its erasure. Retain its initial part $J$ up to and including the first exit from $D_{\lfloor l/2\rfloor}$. Sum over all continuations from $z$ ending at $b$ that avoid $J$ and stay inside $D_n$. The initial stop need not be a first hit of $b$, which is why the Green factor above is useful. These walks retain $J$ in the final erasure, and no walk is counted twice since the initial stop is its first exit. Their continuation weight is $`G_{D_n\setminus J}(z,b)`$, interpreted as zero if $b\in J$. By symmetry and the strong Markov property this is at least

```math
c\,\mathbb P_b\{W[0,\sigma_{D_l}]\cap\alpha=\varnothing\}.
```

Indeed after reaching any exit vertex $y$ of $D_l$ while avoiding $\alpha$, the Green function to $z$ in $D_n\setminus J$ is bounded below uniformly. For $y$ within $l/30$ of $z$ use the disk of radius $l/5$ at $z$ and the potential kernel formula. For all remaining $y$ apply the scale-invariant Harnack inequality along the annulus $`0.8l<|x|<1.2l`$ away from the pole $z$, connecting to a point at distance between $l/50$ and $l/30$ from $z$. A bounded number of disks of radii comparable to $l$ suffices uniformly by following the circle away from the pole. This annulus misses $J$ for large $n$.

Averaging the probability over $\alpha$ gives exactly $\mathrm{Es}(l)$ by symmetry over the four possible first steps of the independent walk from zero. By [Masson, Theorem 5.7](https://arxiv.org/pdf/0806.0357), $\mathrm{Es}(l)=l^{-3/4+o(1)}$. Dividing the walk weight by $`G_{D_n}(b,b)`$ and using (14) bounds from below the probability that $P$ reaches radius $\lfloor l/2\rfloor$. Every vertex of $P$ except the meeting point belongs to just one arm. Even if the far vertex is the meeting point, its neighbor on an arm is still outside $D_{n/40}$ for large $n$. This proves (15).


### Matching starts as in the proposal

The exponent in (15) also holds for the **maximum probability** over two deterministic prefixes in $D_2$ that both start at $c=(1,1)$ and both end at $0$. In this assertion the common suffix is still $W$ from zero. This removes the change of starting point from the sharpness example. The maximizing prefixes can be taken from a fixed finite list, with the choice allowed to depend on $n$.

Let $`Q=D_2=\{-1,0,1\}^2`$ and write $m_D(\lambda)$ for the total unrestricted walk weight erasing to a specified simple path in $D$, as above. Use the preceding lower bound on the total weight of erasures from $a$ to $b$ reaching radius $\lfloor l/2\rfloor$. From each extract the subpath $\lambda$ between the last vertex $x$ of $Q$ before first reaching that radius and the first vertex $y$ of $Q$ afterwards. Then $x\ne y$ are on the eight-vertex perimeter and $\lambda$ avoids $`K=Q\setminus\{x,y\}`$.

We detail why throwing away the two end segments and forbidding $K$ costs only powers of $\log n$. In this paragraph $D=D_n$. For a path decomposed as $`\lambda_1*\lambda*\lambda_2`$ at $x,y$,

```math
m_D(\lambda_1*\lambda*\lambda_2)
\le m_D(\lambda_1)m_D(\lambda)m_D(\lambda_2).
```

Indeed the edge factors agree, and the Green factors may be taken in any vertex order by the determinant identity. Take the vertices of $\lambda$ first. Remaining diagonal Green factors can only increase on dropping earlier exclusions, and duplicate endpoint factors on the right are at least one. Summing over the two discarded paths costs at most $`G_D(a,x)G_D(y,b)=O((\log n)^2)`$, since summing unrestricted weights over all erasures gives the ordinary Green function. Also

```math
\frac{m_D(\lambda)}{m_{D\setminus K}(\lambda)}
=\frac{\det(I-P_{D\setminus K})}{\det(I-P_D)}
 \frac{\det(I-P_{D\setminus\lambda})}{\det(I-P_{D\setminus(\lambda\cup K)})}
\le (C\log n)^{|K|}.
```

The first ratio is a product of diagonal Green functions by successive deletions and the second is at most one. Thus for some ordered pair $x,y$ the first-hit erasure from $x$ to $y$ before hitting $K$ or exiting $D$ reaches the stated radius with probability at least $n^{-3/4-o(1)}$. Here we used the finiteness of the list of pairs and divided by $G_{D\setminus K}(y,y)\le C\log n$.

Run a fresh walk from $x$ to the first hit of $K$ or the exterior of $D$. Require exit to the exterior. In (14) one can additionally prescribe this exit, paying the factor $`\mathbb P_y(T_{D^c}<T_K)`$ on the right. Indeed the first replacement of trees preserves the actual terminal vertex, since exactly one target is present, and in the first-entrance tree the path to $y$ is fixed before the continuation from $y$. The strong Markov property now gives the factor, followed by the second replacement. Use separate target vertices when recording the terminal location. This factor is at least $c_1/\log n$ uniformly over $x,y$. From a perimeter point one can follow a fixed outward path to a sufficiently large fixed radius while avoiding $Q$ after the first step. From there optional stopping of $a(\cdot)$ on hitting $Q$ or exiting $D$ gives the bound, since the starting potential can be made larger than its maximum on $Q$ by a fixed amount. We have obtained a walk from $x$ avoiding $K$ until exit, visiting $y$, and having a final last-exit tree path between $x,y$ of radius at least $\lfloor l/2\rfloor$, with probability at least $n^{-3/4-o(1)}$.

Choose an unused corner of $Q$ distinct from $x,y$, and rotate so this corner is $c$. Precede that walk by a fixed shortest path $H$ from zero to $x$, which costs a factor at least $1/16$ in the probability for $W$. Use as prefixes the two perimeter paths from $c$ to $x$ in opposite directions, each followed by the reverse of $H$ to zero. One perimeter path meets $y$ before $x$, the other does not. If $H$ has an intermediate vertex $z$, it is a side midpoint adjacent to $x$. When $z\ne y$, the walk after $x$ avoids $z$ and its last departure in $W$ is to $x$. On the perimeter arc through $y$, any such $z$ present before $x$ must come after $y$, since it is adjacent to $x$ along the perimeter. If $z=y$, its last visit is in the walk after $x$. Consequently the full last-exit rules send one erasure into the final tree at $x$ and the other at $y$ (possibly through $z$ on the way to $x$). There is no other contact with the earlier portions of the perimeter paths. The same far-vertex argument as for (15) gives disagreement outside $D_{n/40}$. The constants and logarithmic losses leave the exponent unchanged, and (12) supplies the upper bound.

This proves a statement about different vertex sets at macroscopic radii. It gives no lower bound on rescaled Hausdorff distance.

## Scope and verification

The dichotomy excludes intermediate probabilities and every finite or countably infinite multiplicity greater than one. It reduces the question to whether the single normalized outer piece has $q=0$. The scale law gives the precise count asymptotics for (3) in terms of that same parameter. The topology result constrains all candidates on one event. The discrete estimate rules out the proposal's small-prefix mechanism persisting with positive limiting probability for a fresh common walk suffix. There is no argument here that every competing Brownian arc can be approximated by modifying only the prefix of that particular suffix. Also, convergence in law of a walk and its erasure cannot supply this missing assertion.

Run `python3 -B verify_all.py` in the workspace with the three requested thread variables set to 1. The companion `verification_output.txt` is captured stdout. The program compares three exact computations of (14) including the missing mass, using paired chronological stacks, a walk stopped at its first target, and enumeration of rooted forests. It rejects the substitution of ordinary tree weights on a triangle. It also checks the arbitrary-prefix and last-exit identities on finite words, the routing on the eight-vertex perimeter for the matching-start argument, and the inclusive crossing-index expectation used in (6) on a dependent toy law. These tests verify finite identities only. The analytic estimates and the probability-one statements rely on the proofs and cited theorems, and the checks give no numerical value of $q$.
