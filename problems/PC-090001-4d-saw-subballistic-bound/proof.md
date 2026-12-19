# A logarithmic upper bound on displacement for strict walks in four dimensions

**Scope.** Partial result on [PC-90001](https://github.com/OpenRSI-Foundation/physics-commons/issues/81). Let $P_n$ be uniform on nearest-neighbour self-avoiding walks of $n$ steps from $0$ in $\mathbb Z^4$. Put $`D_n=\max_{i,j}\Vert\omega_i-\omega_j\Vert_\infty`$ and $`M_n=E_n\Vert\omega_n\Vert_2^2`$. All logarithms are natural. Set

```math
\alpha=\frac{\log 3}{\log(9/2)}=0.730\ldots .
```

**Theorem.** For every $`0<\gamma<1`$, there is $C_\gamma$ such that for all sufficiently large $n$,

```math
 P_n\left(D_n>C_\gamma\frac{n}{(\log n)^\alpha}\right)
 \le \exp(-n^\gamma).
 \qquad\text{In particular}\qquad
 M_n=O\left(\frac{n^2}{(\log n)^{2\alpha}}\right).
```

Two consequences also sharpen the dependence on speed and the bridge average in [Theorems 1.2 and 1.4 of Arikök et al.](https://arxiv.org/abs/2610.40520) in this dimension. For some $C$ and all $`0<v\le1`$,

```math
 P_n(D_n\ge vn)\le\exp(-n/T(v))\quad(n\ge T(v)),\qquad
 T(v)=\exp(C v^{-1/\alpha}).
```

If $b_j$ counts vertical bridges and $\mu$ is the connective constant, then

```math
 \frac1n\sum_{j=1}^n b_j\mu^{-j}=O((\log n)^{-\alpha}).
```

The corresponding scales in that work are an iterated exponential of height $O(\log(1/v))$ and $O(1/\log\log n)$, respectively.

The factor $(\log n)^{2\alpha}$ is a saving relative to the ballistic scale $n^2$. The proposed $n(\log n)^{1/4+o(1)}$ is much smaller. Neither that asymptotic nor its negation follows.

[Clisby, equations (1) and (4)](https://arxiv.org/abs/1703.10557) gives the observable, prediction and numerical evidence. [Slade, §2.1.3 and Table 1](https://arxiv.org/abs/1808.04476) gives the open strict-walk prediction in root-mean-square form. [Arikök, Panagiotis, Pischke and Powell, Corollary 1.3](https://arxiv.org/abs/2610.40520) gives the radius threshold $n\exp(-c\log^\ast n)$ at $\gamma=2/3$. The theorem improves its order in dimension four, since $\log^\ast n=o(\log\log n)$. Diameter and maximum radius differ by at most a factor two in a fixed norm. The [earlier finite verifier](https://github.com/OpenRSI-Foundation/physics-commons/issues/1426) concerns a different, finite question.

**Method and credit.** We build on [Lu, *Counting and displacement of square-lattice self-avoiding walks*, v2, §§2, 6–7](https://arxiv.org/abs/2612.12470v2), in particular the selection of descents, the factor three in an irreducible bridge, truncated renewal speeds and exchanging coordinates at two diagonal cuts. Lu's stronger planar rate in Theorem B uses a planar fold estimate. We give all arguments needed here. We charge a polynomial cost for opening only **small** descents inside a prescribed interval with no single crossings. The operation preserves vertical bridges even when the descents are diagonal. We control larger descents by the speed at a shorter length, using both diagonals on the same time partition. The two changes of scale are from $n$ to about $n^{2/3}$ and then to its cube root. They explain the $2/9$ in the proof.

## 1. Counting preliminaries

Write $c_j$ for the count from zero, $`\mu=\inf_{j\ge1}c_j^{1/j}`$, and give a walk of length $j$ weight $\mu^{-j}$. Write $w$ for sums of these weights. Cutting implies submultiplicativity, and division into fixed length blocks and a remainder gives $c_j^{1/j}\to\mu$. In particular $w(\text{length }j)\ge1$. All pieces are translated to start at zero when counted.

Take vertical coordinate $y$ and one transverse coordinate $x$. A vertical bridge of length $`l>0`$ satisfies $`0<y_i\le y_l`$ for $1\le i\le l$. Its height is $y_l$. A line of index $a$ in an integer coordinate $z$ means the level $a+1/2$. A single crossing means exactly one step across this line. For $`0\le a<z_l`$ it goes upwards. Its cut time is the time just **before** that step.

Cutting a vertical bridge at all its vertical single crossings and at its end gives a unique concatenation of irreducible bridges, called pieces. Indeed the past is at or below the cut level and the future strictly above it. Conversely concatenation separates the vertical ranges and preserves exactly the cuts of the constituents, with the joining times included. An irreducible bridge of height $h$ has no single crossing of index in $`[1,h)`$. Total weight at each bridge length is at most one, by concatenating arbitrary sequences of that fixed length and taking roots.

The weights of the pieces sum to one. For fugacity $`0<z<1/\mu`$ the geometric sum over sequences of pieces is bounded by $`\sum c_j z^j<\infty`$, so at criticality their sum is at most one. If strictly less, the total critical weight of nonempty bridges would be finite. A strict half-space walk ($`y_i>0`$ for $`i>0`$) splits at alternate last maxima and minima into bridges after reflection, with strictly decreasing heights. If $u_h$ is the weight of bridges of height $h$, the weight of all such walks including the empty one is at most $`\prod_{h\ge1}(1+u_h)<\infty`$. Splitting a general walk at its first minimum, reading the prefix backwards and prepending an upward step to the suffix, gives two such walks. This contradicts $\sum c_j\mu^{-j}=\infty$. Denote the resulting probability law on pieces by $Q$, their length by $\ell$ and height by $Y$. For fixed piece count $k$, independent sampling from $Q$ gives precisely critical weight.

We need the four-dimensional counting bound of [Kesten, *On the Number of Self-Avoiding Walks. II*](https://doi.org/10.1063/1.1704216),

```math
 c_j\mu^{-j}\le \exp(C j^{1/3}\log(j+2)). \tag{1}
```

Here is a proof for completeness. It suffices by the first-minimum split to treat strict half-space walks of length $n$. Peel off bridges as in the decreasing-height decomposition until none remain or the next bridge has length at most $n^{2/3}$. The peeled long bridges cost at most $(2n+2)^{O(n^{1/3})}$ in weight by specifying lengths and signs. For the remaining walk, let $\beta$ be its first bridge, of height $h$ and length $b\le n^{2/3}$. If there is no remainder, the bound on bridges suffices. Otherwise the reflected remainder $\xi$ is a nonempty strict half-space walk of height at most $h$.

Put $r=\lceil n^{1/3}\rceil$. Follow $\xi$, a shortest coordinate path from its end to a point $p$ in the forward half of the radius- $r$ sup-norm cube there, then $\beta$ translated to $p$. There are at least $r^4$ candidate points, all at or above the last height of $\xi$. The connector has length at most $4r$ and stays between its endpoint heights. Every vertex after the original start has positive height, and the new final height is at least $h$, hence maximal. Some choice of $p$ gives at most $(n+1)(b+1)/r^4=O(r)$ coincidences between $\xi$ and $p+\beta$, by counting pairs over all translations. The connector adds $O(r)$ repeated visits. Erase simple loops successively at the first repeated vertex. Each deletion reduces the excess of vertex visits over distinct vertices, so there are $O(r)$ deletions. We retain a bridge, since the initial height is unique and the final height maximal.

Rooted oriented simple loops of a given length $j$, including the two-step return, have weight at most polynomial in $j+1$. Split cyclically at a minimum and a maximum in a coordinate with positive span, read both arcs upwards and prepend one upward step to each. They are bridges. Recording the coordinate, arc lengths, original root index and orientation suffices for recovery. Thus the erased loops with their lengths and reinsertion indices in reverse order cost at most $(2n+2)^{O(r)}$. Recording the split lengths costs a polynomial factor and recovers $\xi,\beta$ from the reconstructed walk, and the extra connector costs at most $\mu^{4r}$. This proves (1).

## 2. Small descents in a gap between single crossings

Consider a vertical bridge of length $l$ and take $z=y$ or $z=y+\sigma x$ with $\sigma=\pm1$. In each case increments are $0,\pm1$. Fix integer endpoints $`0\le u<v\le z_l`$ such that no line of index in $`[u,v)`$ is crossed just once. For every such index $a$, among pairs of times $`i<j`$ with $`z_i>a\ge z_j`$ maximize $`z_i-z_j`$, then $z_i$. Such pairs exist because a downcrossing occurs. For the chosen levels $P,B$ take $j$ the last visit to $B$ and $i$ the last visit to $P$ before $j$. Keep distinct level pairs just once, calling these records. Write $d=P-B$ for their drops.

The whole prefix through $i$ is at most $P$, the portion $(i,j]$ is in $`[B,P)`$, and the suffix after $j$ is strictly above $B$. Indeed an earlier higher peak before $j$ or a lower trough after the first $P$ would improve the maximization. A peak determines its trough by the minimum after the first visit to the peak. For $`P'>P`$ the first visit to $P'$ is after the last $B$, or the original choice at $a$ would be beaten. Also $`B'>B`$, since otherwise $(P',B')$ would beat it. Thus the time intervals are disjoint and ordered. Their level intervals $`[B,P)`$ cover $`[u,v)`$.

Fix an integer $D\ge1$. Let $J$ count records with $d\le D$ and $`u\le B<P\le v`$. We have

```math
 \sum_{d>D} d\ \ge\ v-u-DJ-2D. \tag{2}
```

Indeed any omitted small interval meeting a boundary covers only levels within $D$ of that boundary. The number of large records is at most $l/D$ by disjointness.

**Marking estimate.** For fixed $l,u,v,z$ and $p\ge0$, with the sum over the indicated vertical bridges satisfying the gap condition,

```math
 \sum_\omega \mu^{-l}\binom{J}{p}\ \le\ (25D^2)^p. \tag{3}
```

Choose $p$ of the counted records. For each, reflect the increments on the segment from $i$ to $j$ to reverse $z$. For $z=y$ negate the vertical increment. For $z=y+\sigma x$ send the pair of increments $(a,b)$ in $(y,x)$ to $(-\sigma b,-\sigma a)$, fixing other coordinates. Continue with original increments on the suffix, thereby translating it. For one operation the three ranges in $z$ are at most $P$, in $(P,P+d]$, and strictly above $P+d$, excluding the initial vertex of each new part. Each part is simple. The vertical increase at a middle vertex is $2(P-z_t)$ in the axial case and $P-z_t$ in the diagonal case. It is nonnegative and bounded by the increase at the endpoint, so the result is still a vertical bridge.

Work in time order. Each later record is shifted by $2d$ in $z$ and retains the required prefix bound because $`P+d<P'+2d`$. The gap interval expands to $`[u,v+2\sum d)`$. At each operation, crossing counts below $B$ and at or above $P$ in the old path persist, respectively below $B$ and at or above $P+2d$ in the new path, with the latter indices increased by $2d$. This follows from the three original ranges. Hence at most $3d$ new single lines in the expanded interval are possible, all unaccounted-for indices lying in $`[B,P+2d)`$. The two lines $P,P+d$ in current coordinates are single by the strict inequalities at the joins. Later operations preserve them since the next shifted trough is $`B'+2d>P+d`$. All $2p$ marks are in the final expanded interval, and their indices in order give the successive pairs of cut times. Reversing the indicated increment transformations recovers both input and choice.

The expanded interval's upper endpoint need not be supplied to the decoder. Use the first $3Dp$ single lines with indices at least $u$, or all such lines if fewer. These include all marks, since the expanded interval contains at most $3Dp$ single lines. Thus there are at most $\binom{3Dp}{2p}\le(3eD/2)^{2p}$ choices for $`p>0`$. The output has weight sum at most one at length $l$. This proves (3), including the trivial $p=0$ case.

In particular summing (3) with factors $(100D^2)^{-p}$ and using $\log(1+x)\ge x/2$ for $0\le x\le1$ gives

```math
 \sum_\omega \mu^{-l}\exp\big(J/(200D^2)\big)\le 2. \tag{4}
```

For an axial piece we use $`[1,Y)`$ and set $J=0$ for $Y=1$. Summing (4) over lengths and heights at most $N$ costs at most $2(N+1)^2$. For a general vertical bridge one may sum over all gaps and the three directions at polynomial cost.

## 3. A record speed and the variation it permits

For $j\ge 3$ put $E(j)=j^{1/3}(\log j)^8$. Define $v_j$ to be the smallest $b/j$, with $b$ a nonnegative integer, for which

```math
 w(\text{length }j,\ D_j>b)\le e^{-E(j)}.
```

We show $v_j=O((\log j)^{-\alpha})$. Suppose otherwise. There are arbitrarily large record indices $N$ for

```math
 v_j F(j),\qquad F(j)=(\log j)^\alpha\exp((\log j)^{-1/100}),
```

with record values tending to infinity. All asymptotics below are along them. Use the following parameters, rounding lengths down.

```math
\begin{aligned}
 L&=\log N,\quad V=v_N,\quad \eta=10^{-5}L^{-1/100},
 \quad e_0=L^{-3},\\
 q&=N^{2/3}e^{-4\sqrt L},\qquad
 D=N^{2/9}e^{-5\sqrt L},\qquad m=N^{2/9}e^{-6\sqrt L}.
\end{aligned} \tag{5}
```

In particular $V\ge L^{-1}$ eventually and $e_0=o(\eta V)$. Crucially,

```math
 v_m\le V F(N)/F(m)\le (3-300\eta)V. \tag{6}
```

In fact $\log(F(N)/F(m))=\log 3-((9/2)^{1/100}-1)L^{-1/100}+O(L^{-1/2})$, and $`(9/2)^{1/100}-1>0.015`$. The extra exponential in $F$ supplies slack at the endpoint exponent.

**Variation estimate.** On walks of length $l$, $q\le l\le 2N$, outside a family of weight at most $\exp(-c l m^{-2/3}L^5)$, every collection of at most $20l/D$ time intervals with disjoint interiors satisfies

```math
 \sum_I \Vert\Delta_I\omega\Vert_\infty
 \le v_m \sum_I |I|+O(e_0 l). \tag{7}
```

Here length counts steps and $\Delta_I$ is the increment between endpoints. Split into $k=\lfloor l/m\rfloor$ full blocks and a remainder. The weight of having at least $e_0 k$ blocks violating the diameter threshold at $m$ is at most

```math
 2^k\exp\big(C(k+1)m^{1/3}\log(m+2)-e_0 k E(m)\big)
```

by (1), ignoring avoidance between blocks. This gives the asserted exception. Each complete good block in an interval contributes at most $m v_m$ to the triangle bound. All bad blocks together cost at most $e_0l$ steps, and boundary blocks and remainder cost $O(ml/D+m)=o(e_0l)$. This proves (7) simultaneously, even for intervals chosen from the walk. Its exception at $l=N$ is $o(e^{-2E(N)})$, and uniformly for $l\ge q$ it is smaller than every inverse power of $N$, as $q m^{-2/3}=N^{14/27+o(1)}$.

For one axial piece of length $q\le l\le N$ with $`Y>1`$, take the gap $`[1,Y)`$. For $Y=1$ use no records. In addition to (7), impose $DJ\le e_0l$. By (4), the weight of exceptions summed over these lengths is at most $2(N+1)^2\exp(-e_0q/(200D^3))$, again smaller than every inverse power because $q/D^3\sim e^{11\sqrt L}$. Partition at both ends of the records with drops greater than $D$. Summing absolute vertical increments gives at least $`Y+2\sum_{d>D}d`$ by the signed total. Thus (2), (6), (7) give, apart from these exceptions,

```math
 3Y\le v_m l+O(e_0l+D+1),\qquad Y\le (1-90\eta)V l. \tag{8}
```

We also have $`\max_i |x_i|\le 4Vl`$ there, by (7). We will use (8) under $Q$ and need a separate, stronger aggregate estimate for a fast length- $N$ walk.

## 4. A fast walk forces a high renewal speed

For positive integers $s$ write

```math
 A(s)=E_Q(\ell\wedge s),\quad C(s)=E_Q[\ell\mathbf1_{\ell\le s}],
 \quad B(s)=E_Q[Y\mathbf1_{\ell\le s}],\quad r(s)=B(s)/A(s).
```

We claim that for some dyadic integer $s$ in

```math
 [N^{2/3} e^{-3\sqrt L},\,N^{2/3}e^{-2\sqrt L}]
 \qquad\text{we have}\qquad r(s)\ge (1-\eta)V. \tag{9}
```

For any vertical bridge of length at most $N$ consider its pieces $`(\ell_i,Y_i)`$ and the axial counts $J_i$ of §2. Except for total bridge weight $o(e^{-2E(N)})$ we have

```math
 D\sum_{\ell_i>q}J_i\le e_0 N. \tag{10}
```

Indeed for each piece count $k\le N$ specify at most $N/q$ indices. Use the exponential moment (4) summed over possible lengths and heights at the specified indices, with $\ell_i\le N$, and total probability one elsewhere. Sum over $k$ and the possible sets of indices. The bound is

```math
 \exp\left(O((1+N/q)L)-\frac{e_0N}{200D^3}\right)=o(e^{-2E(N)}).
```

This uses $q/D^3\sim e^{11\sqrt L}$ and $N/D^3\sim N^{1/3}e^{15\sqrt L}$.

Except for the same order of exceptional weight, for every dyadic $s$ in (9),

```math
 \sum_{\ell_i\le s}Y_i \le r(s)\sum_i(\ell_i\wedge s)+e_0N. \tag{11}
```

To see this, fix $k,s$. If $`kA(s)>2N`$, the probability that the pieces fit in $N$ steps is at most

```math
 \exp\left(\frac{N-(1-e^{-1})kA(s)}s\right)
```

by the chord bound for $e^{-x}$ on $[0,1]$ applied to $(\ell\wedge s)/s$. Otherwise $Z=Y\mathbf1_{\ell\le s}-r(s)(\ell\wedge s)$ has mean zero, $|Z|\le \ell\wedge s$, $E_Q Z^2\le sA(s)$. For $\theta=e_0/(4s)$, $E_Q e^{\theta Z}\le\exp(\theta^2sA(s))$ by $e^x\le1+x+x^2$ for $|x|\le1$. The upper tail beyond $e_0N$ for the sum is at most $\exp(-e_0^2N/(8s))$. Both estimates allow the union over $k,s$ since $N/s\ge N^{1/3}e^{2\sqrt L}$.

Now by minimality of $v_N$, walks of diameter at least $VN$ have weight greater than $e^{-E(N)}$. The diameter is attained on an axial bridge segment, by choosing the first of the two extreme levels reached, taking its last visit before the first hit of the opposite extreme and orienting the axis accordingly. After summing over positions and signed axes, any exceptional bridge family above costs at most a further $N^{O(1)}\exp(O(N^{1/3}L))$ by (1) for unrestricted ends. Hence some such fast walk satisfies (7) at $N$ and its chosen bridge satisfies (10) and (11).

For this bridge choose a dyadic $s$ in (9) with $`s\thinspace|\lbrace i:\ell_i>s\rbrace|=O(N/\sqrt L)`$. This follows by summing over the $\asymp\sqrt L$ dyadic choices, since each $\ell_i$ contributes at most $2\ell_i$. Write $T$ for the total length of pieces longer than $s$. In each of these pieces partition at the ends of its large records as in (8), retaining the entire piece as one interval if there are no large records. Altogether there are at most $N/q+2N/D$ intervals. Applying (7) to their union and using (2), (10) gives

```math
 3\sum_{\ell_i>s}Y_i
 \le v_m T+O(e_0 N+(D+1)N/q)
 \le (3-300\eta)VT+O(e_0N).
```

If $`r(s)<(1-\eta)V`$, (11) bounds the remaining height by $(1-\eta)V(N-T+O(N/\sqrt L))+e_0N$. Together these estimates give height strictly less than $VN$, a contradiction. This proves (9).

## 5. Sampling many tall, narrow bridges

Fix $s$ from (9). For every $q\le R\le s$, (8) implies

```math
 B(R)\ge (1-\eta)VA(s)
 -(1-90\eta)V\big(C(s)-C(R)\big)-N^{-10}
 \ge (1-90\eta)VC(R)+89\eta VA(s)-N^{-10}. \tag{12}
```

Indeed a piece in the exceptional set with length at most $N$ costs at most $N$ times its probability in the expectation. In particular $A(q)\ge B(q)\ge\eta V A(s)$, and $B(R)\ge (1-2\eta)VC(R)$ for this whole interval.

Choose a dyadic $R$ between $q e^{\sqrt L/4}$ and $s/2$ such that

```math
 RQ(\ell>R)=A(R)-C(R)
 \le 2(A(R)-A(R/2))=O(A(R)\log L/\sqrt L). \tag{13}
```

The inequality follows by inspecting $`\ell>R`$. Such a scale exists since the relative increment $(A(R)-A(R/2))/A(R)$ is bounded by $\log(A(R)/A(R/2))$, the sum of these log ratios is at most $\log(A(s)/A(q))=O(\log L)$ and there are order $\sqrt L$ choices. Put

```math
 t=R L^{1/4},\qquad k_0=t/C(R),\qquad H=Vt .
```

Thus $k_0\ge L^{1/4}$, $C(R)\sim A(R)$ and $`k_0Q(\ell>R)=o(1)`$.

We give the needed concentration details. In independent samples, use the length, height and signed transverse displacement of a piece only if it has length at most $R$ and, for lengths at least $q$, satisfies $Y\le(1-90\eta)V\ell$ and $`\max_i|x_i|\le4V\ell`$. Set all three variables to zero otherwise. These tests are invariant under changing the sign of $x$. The means are $C(R)+O(N^{-10}), B(R)+O(N^{-10}),0$ respectively. Their second moments are bounded by

```math
 RC(R),\qquad O((q+V^2R)C(R)),\qquad O((q+V^2R)C(R)),
```

using $\ell^2\le q\ell$ below $q$. The last two bounds are $O(V^2 RC(R))$ by the lower limit on $R$. For every fixed $K$, with probability $1-o(1)$ no piece among the first $\lfloor Kk_0\rfloor$ was discarded, by (13) and the exception bound in (8). Simultaneously at every partial sum up to this index, length and height differ from $kC(R)$ and $kB(R)$ by at most $\eta^2 t$ and $\eta^2 H$ respectively, and transverse displacement is at most $\eta^2 H$ in absolute value, with probability $1-o(1)$. Indeed the variance of the final sum divided by the corresponding squared tolerance is $O_K(R/(\eta^4 t))=o(1)$. For centered independent sums the maximal probability has the same bound by stopping at the first crossing of the tolerance in absolute value and using mean zero of the remaining increments in the second moment. The negligible errors in the means can be absorbed by halving the tolerances. Inside each piece the extra transverse fluctuation from its start is at most $q+4VR=o(\eta^2H)$.

For $`k_0\le k\le 1.1 k_0`$ the resulting vertical bridges therefore have, with probability $1-o(1)$ uniformly in $k$, length $l$, final height $h$ and width satisfying

```math
 0.9t\le l\le 1.2t,\qquad h\ge(1-3\eta)Vl,\qquad
 \max_i |x_i|\le 2\eta^2 H. \tag{14}
```

Here we used (12). Distinct piece counts are disjoint, giving weight at least $0.09k_0$ for large $N$.

In contrast the weight of all vertical bridges of length at most $2t$ with $|x_l|\ge\eta H$ is $o(k_0)$. Up to $Kk_0$ pieces this follows by the same concentration for each fixed $K$. For larger counts the chord bound of §4, this time at scale $t$, gives

```math
 Q^{\otimes k}\big(\sum\ell_i\le 2t\big)
 \le \exp(2-(1-e^{-1})k A(t)/t)
 \le \exp(2-(1-e^{-1})k/k_0),
```

where $A$ can also be evaluated at real cutoffs and $A(t)\ge C(R)$. Summing and then sending $K$ to infinity proves the assertion. Counting all output piece counts will be important.

## 6. Two diagonal directions force an exchange

Retain the bridges in (14) satisfying (7) and $DJ\le e_0l$ for every eligible gap in each diagonal $z^\pm=y\pm x$. Their weight is still at least $0.08 k_0 $. In fact the lost weight is $o(1)$ by (7) and (4) with a polynomial union bound, since $l\ge q$ and $q/D^3\sim e^{11\sqrt L}$.

For one diagonal write $W=z_l$. Seek two single lines $`a<b`$ in

```math
 [4\eta H,W-4\eta H],\qquad b-a\ge 4\eta H. \tag{15}
```

Suppose neither direction works. In each direction the interior single lines fit in a span less than $4\eta H$ if present. Removing the two end regions and that span leaves at most two integer intervals with no single lines of total length at least $W-12\eta H-O(1)$. In each of those intervals use (2). For clarity, if a large record covers parts of both intervals we count it only once. The selections use the same maximization for each index independently of the interval. The union of the small-record coverage inside those gaps has size at most $2e_0l+4D$ by the proof of (2). Thus the distinct large records in this direction give disjoint time intervals with total drop at least

```math
 W-12\eta H-O(1+e_0l+D).
```

Form one time partition using the ends of all these large records in both directions and the walk endpoints. There are at most $4l/D+1$ intervals. In each direction the sum of absolute increments is at least its endpoint value plus twice the indicated drop, since refinement cannot decrease negative variation. Also

```math
 \tfrac12\big(|\Delta z^+|+|\Delta z^-|\big)
 =\max(|\Delta y|,|\Delta x|)\le\Vert\Delta\omega\Vert_\infty .
```

The two endpoint values sum to $2h$. Consequently, by (7) and (6),

```math
 3h-24\eta H-O(1+e_0l+D)
 \le v_m l+O(e_0l)\le (3-300\eta)Vl+O(e_0l).
```

This contradicts (14), since $H\le Vl/0.9$ and $1+e_0l+D=o(\eta Vl)$. Hence at least one direction works.

Take a subfamily of weight at least $0.04 k_0$ with the same working sign $\sigma$. Use $z=y+\sigma x$ and choose the lexicographically first pair in (15) using only the $z$ sequence and the fixed parameters. Let $i,j$ be the cut times. On the steps from $i$ to $j$ replace increments $(a',b')$ of $(y,x)$ by $(\sigma b',\sigma a')$, keeping every other increment unchanged. This preserves the $z$ sequence. The three ranges in $z$ are at most $a$, in $(a,b]$, and above $b$, excluding the starting vertices of the last two parts. The walk stays simple. Repeating the operation on the same selected pair restores the input. Thus the map is injective, including when other coordinates move.

Here are the vertical endpoint checks. Write $`w_0=\max_i |x_i|`$. The prefix has height at most $a+w_0$. The transformed middle has height within $3w_0$ of $a$, since there it equals $`a-\sigma x_i+\sigma(x_r-x_i)`$ at time $r$. The suffix is translated vertically by $`-(b-a)+2\sigma(x_j-x_i)`$. Starting at $j$, its original heights were at least $b-w_0$, so the translated heights are at least $`a-5w_0>0`$. Its final height is at least $`a+4\eta H-5w_0>a+3w_0`$, using $|W-h|\le w_0$. It remains highest on the suffix, so the output is a vertical bridge. Its signed transverse endpoint $\sigma x'_l$ is at least $`b-a-5w_0>\eta H`$. These inequalities follow from $w_0\le 2\eta^2 H$.

The image weight is at least $0.04 k_0 $, contradicting the $o(k_0)$ bound of §5. This excludes the assumed record sequence and proves the stated bound on $v_j$.

## 7. Return to fixed length

For $`0<v\le1`$ choose $m'=\lceil\exp(A v^{-1/\alpha})\rceil$ with a sufficiently large absolute $A$. Then $u=C_0(\log m')^{-\alpha}$ satisfies $v_{m'}\le u\le v/4$ by the record bound, and $1/m'\le v/4$. For $n\ge(m')^2$ split an $n$-step walk into $k=\lfloor n/m'\rfloor$ full blocks of length $m'$ and a remainder. If at most $uk$ full blocks violate their diameter threshold, the total diameter is at most $`2nu+m'\le 3vn/4<vn`$. Otherwise the same block counting as in (7) bounds the weight by

```math
 2^k\exp\left(O((k+1)(m')^{1/3}\log(m'+2))-ukE(m')\right)
 \le e^{-k}\le \exp(-n/(2m')).
```

Indeed $`8-\alpha>1`$, so increasing $A$ ensures the inequality uniformly. This also bounds the probability because $c_n\mu^{-n}\ge1$. Choose $C$ in $T(v)$ so that $T(v)\ge(m')^2\ge2m'$. For fixed $\gamma$ take $v=C_\gamma(\log n)^{-\alpha}$ with $C_\gamma$ large enough that $T(v)\le n^{1-\gamma}$. Finally $`\Vert\omega_n\Vert_2\le2D_n`$ and deterministically $`\Vert\omega_n\Vert_2\le n`$. Splitting the expectation at the diameter threshold gives the claimed second moment bound.

For the bridge average, sum the critical weights of bridges of all lengths $j\le n$. Those of length $j\ge3$ exceeding diameter $j v_j$ have bounded total weight, since $`\sum_{j\ge3}e^{-E(j)}<\infty`$. Each remaining bridge has at most $O(n/(\log n)^\alpha)$ pieces, since their number is bounded by the height and $j v_j=O(n/(\log n)^\alpha)$ for $3\le j\le n$ by separating $j\le\sqrt n$ from larger $j$. The first two lengths contribute a constant. For any given piece count the weight over **all** lengths is one by §1. This proves the bridge estimate.

## Verification scope

Run `python3 -B -IS -W error verify_all.py`. The independent finite checks exercise the descent selection, the crossing labels and inverse, both types of bridge transformation, the two-step normalization, and some numerical inequalities. They include flat height steps and several simultaneous marks. Two deliberately incorrect maps must fail. These checks do not certify the estimates as $n\to\infty$. The asymptotic argument above requires mathematical review.
