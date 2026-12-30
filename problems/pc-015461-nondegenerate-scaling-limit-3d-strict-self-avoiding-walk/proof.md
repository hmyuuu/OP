# A quantitative modulus for the three-dimensional strict walk

**PC-15461 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

Use nearest-neighbour walks with distinct vertices, rooted at zero in $\mathbb Z^3$. Write $c_n$ for their count and $\mathbb P_n$ for the uniform law. Write $X^{(n)}$ for linear interpolation at times $i/n$. Put

$$
 s_n=\frac{n}{\log n}\quad(n\ge3).
$$

All implicit constants below are finite positive absolute constants unless a parameter is indicated. They may change at each occurrence. All logarithms are natural.

**Theorem 1.** For $1/2<\gamma<\beta<1$, there is a constant $C_{\beta,\gamma}$ such that for all large $n$, except on an event of probability at most $\exp(-n^\gamma)$, simultaneously

$$
 |X_j-X_i|_2\le C_{\beta,\gamma}\frac{j-i}{(\log n)}
 \quad(0\le i<j\le n,\ j-i\ge n^\beta).                         \tag{1}
$$

Consequently $X^{(n)}/s_n$ is tight in the uniform topology and even in each little Hölder space of order $0<\alpha<1$. Every limit is supported on paths with a common deterministic Lipschitz bound. For any $a_n/s_n\to\infty$, $X^{(n)}/a_n$ converges to zero in probability in these topologies.

**Theorem 2.** Write $\mu=\inf_{n\ge1}c_n^{1/n}$ and $z=1/\mu$. A vertical bridge of length $n>0$ has heights $0<y_i\le y_n$ at times $1,\ldots,n$. Write $b_n$ for its count and $B(v,n)$ for the total weight $z^n$ per bridge of height at least $vn$. Then

$$
 B(v,n)\le\exp\{-n\exp(-C v^{-1})\},\quad 0<v\le1,           \tag{2}
$$

$$
 \sum_{j=0}^n b_j z^j \le \frac{Cn}{(\log n)^2},
 \qquad b_n z^n \le \frac{C}{(\log n)^2}\quad(n\ge3).     \tag{3}
$$

Here $b_0=1$ and (2) is for $n\ge1$. Only the pointwise assertion in (3) uses an external self-avoiding walk theorem, specified in §9.

**Theorem 3 (local views of the same walk).** For $3\le h\le n$ choose $I$ uniformly in $\{0,\ldots,n-h\}$ independently of the walk. Linearly interpolate the rooted segment

$$
 Z_{n,h}(j/h)=(X_{I+j}-X_I)/s_h,\qquad 0\le j\le h .
$$

As $h\to\infty$ these laws are tight uniformly over $n\ge h$ in the topologies of Theorem 1. Their limits are supported on uniformly Lipschitz paths.

There is more structure if we inspect a random dyadic length. Fix $0<r_0<r_1<1$. Choose $k$ uniformly among integers with $n^{r_0}\le 2^k\le n^{r_1}$, independently of the walk. Set $h=2^k$ and then sample $I$ as above. Every subsequential joint limit of

$$
 (X^{(n)}/s_n,\ I/n,\ \log h/\log n,\ Z_{n,h})
$$

has the form $(Y,U,\Lambda,t\mapsto t V)$, where $U,\Lambda$ are independent uniforms on $[0,1]$ and $[r_0,r_1]$ independent of $Y$. The bounded random velocity satisfies

$$
 \mathbb E[V\mid Y,U,\Lambda]=\Lambda Y'(U) \quad\text{almost surely}. \tag{16}
$$

In particular if the macroscopic path moves with positive probability, every such joint limit along that subsequence assigns positive probability to nonzero velocity. Straightness here concerns the **random dyadic zoom**, with no assertion of straightness at any fixed power of $n$ or for the full curve.

These are upper bounds. There is **no** assertion that a limit at $s_n$ is nonzero. Tightness at a scale carrying a nonconstant limit, convergence of the whole sequence there and identification of the law remain open. For orientation, distinctness alone gives $\max_i|X_i|_\infty\ge((n+1)^{1/3}-1)/2$, far below $s_n$.

### Relation to earlier arguments

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015461/) points to the [iterated-logarithm estimate, Corollary 1.3](https://arxiv.org/pdf/2610.40520) and [Zenodo 25493146](https://zenodo.org/records/25493146), here called **Z**. Z, Theorem 1 and Corollary 2, give an unspecified positive logarithmic power and an $O(1/\log n)$ bridge average. A related [4D submission, issue 3676](https://github.com/OpenRSI-Foundation/physics-commons/issues/3676), here called **D4**, reports displacement exponent $\log 3/\log(9/2)$ on the logarithm. Its [public proof](https://github.com/hmyuuu/OP/blob/main/problems/PC-090001-4d-saw-subballistic-bound/proof.md) uses a four-dimensional counting estimate, but its small-descent and coordinate-exchange maps are dimension independent. The [square-lattice result, Theorem B](https://arxiv.org/pdf/2612.12470v2) has a stronger rate in two dimensions using planarity.

We use the framework of perpendicular turns and an atom tilt from Z, the record method of the square-lattice preprint, and the marking and exchange arguments in D4 §§2 and 6. The key change for speed is to open **large descents in both diagonal directions simultaneously** and count the corresponding images directly among faster bridges. The two families can overlap in time. The other projection is exactly invariant under each operation. A search for stable truncated means then closes the speed induction at log-scale cost $3$ for a speed factor tending to $3$, giving the full power one in (2). We do not claim the earlier exponent or the individual reflection maps as new.

Independently, §§3–5 cut a single four-block bridge to supply both turns, charge the uncertainty at each turn to nearby atom boundaries, and charge confinement to transverse speed on long atoms. Combining (7) with (2) yields (15) and a second logarithmic power in (3). The local limit statement in §10 takes account of the surrounding walk. We include the arguments so that no preprint is needed as a black box for (1), (2), the cumulative estimate or Theorem 3.

## 2. Bridge facts

Use coordinates $(x,y,w)$ with $y$ vertical. An atom is a nonempty bridge with no interior cut. A cut at time $i$ means the height there is a weak prefix maximum and all later heights are strictly greater. Include time zero and the final time as cuts. Equivalently, a nonfinal cut immediately precedes the unique crossing of its unit height slab. Concatenations of bridges are simple, with disjoint successive height ranges except at the joins. Cutting at all cuts gives the unique factorization into atoms.

Submultiplicativity gives $c_n^{1/n}\to\mu$ and $c_n z^n\ge1$. Concatenating arbitrarily many bridges of the same length gives $b_n z^n\le1$. The total critical weight of atoms is one. Indeed, below $z$ the atom series is less than one by geometric summation of the finite bridge series. If at $z$ it were still less than one, the sum of bridge weights $U_h$ over all positive heights $h$ would be finite. Split a walk at its first vertical minimum, read the prefix backwards and prepend a vertical up-step to each of the two resulting walks, translating as needed. Both now have strict initial minima. Cut at the last maximum, then last remaining minimum and so on. Spans are positive and strictly decrease within each list, by the strict initial inequality and the last-visit choice. Reflect descending pieces vertically. The two lists of bridges recover the input. Thus $\sum_n c_n z^n\le z^{-2}\prod_{h\ge1}(1+U_h)^2<\infty$, a contradiction.

In fact concatenating the lists gives a single bridge of length $n+2$ whose height is at least the original vertical span. With the two span lists one recovers every join as the last visit to its cumulative height. For each list, the number of choices at total span at most $N$ is at most

$$
 e^{\sqrt N}\prod_{j\ge1}(1+e^{-j/\sqrt N})\le e^{2\sqrt N}.
$$

Hence $c_n z^n\le z^{-2}e^{4\sqrt{n+2}}$, and for any chosen coordinate the weight of walks with span at least $h$ is at most

$$
 z^{-2}e^{4\sqrt{n+2}} B(h/(n+2),n+2).                        \tag{4}
$$

Let $(L,H,D)$ be length, height and **span in $x$** of an atom under the probability with weights $z^L$. Define

$$
 M(T)=\mathbb E(L\wedge T),\qquad A(t)=\mathbb E[H\,1_{L\le t}].
$$

Then $1/6\le z\le A(t)\le M(T)$ for $1\le t\le T$, with $M(T)\ge1$. For independent atoms the mass of all lists of $k$ atoms is one. If $u_n=b_n z^n$, their renewal sequence satisfies

$$
 \sum_{n\le CT}u_n
 \le \frac{e^C}{1-\mathbb E e^{-L/T}}
 \le 2e^C T/M(T).                                             \tag{5}
$$

We use only fixed $C$ here.

## 3. Confinement with a transverse speed bound

Fix $1\le t\le T$ and $0<q\le1$ satisfying

$$
 \mathbb E[D^2\,1_{\{t<L\le T,\ D>qL\}}]\le1.                  \tag{6}
$$

Set $a=A(t)$, $m=M(T)$ and $F=m/a\ge1$. The principal comparison to be proved in §§3–5 is

$$
 \boxed{\quad T^2\le C t^3 F^{14}\exp(CqF).\quad}              \tag{7}
$$

In particular, paying for the transverse speed only on atoms longer than $t$ matters even if $F$ is large.

Let $b=\lceil B_* t m/a^2\rceil$ with a sufficiently large absolute constant $B_*$. Here and below $b$ without a subscript is a block size. We have $ba\ge B_* t$ and $b\le 2B_*t F^2/m$ because $tm/a^2\ge1$.

**Lemma 3.** Let $k$ be even with $2b\le k\le T/m$. There is a family of $k$-atom bridges of critical mass at least $\exp[-C(1+qF)]$, of length at most $1000km$, satisfying the following from **either** end. At each vertex, let $j$ be the number of full atoms traversed from that end, $s$ the axial distance from that end and $x_e$ its transverse coordinate. Then

$$
 s\ge aj/8\quad(j\ge b),\qquad
 |x-x_e|\le s/50+ab/1000.                                    \tag{8}
$$

One may also prescribe a single integer $l\le k$ in advance and require the first and last $l$ atoms each to have total length at most $1000lm$.

*Proof.* Partition each half from its outer end into the first $b$ indices, then $(r,2r]$ for $r=b,2b,4b,\ldots$, truncating at $k/2$. Give the initial block parameter $r=b$ too. Write $\epsilon=10^{-6}$. On each block impose independently on each atom

$$
 L\le T,\qquad D\le\epsilon r a .
$$

These include every atom of length at most $t$. For example take $B_*=10^8$, so $\epsilon b a\ge t$. Each individual success probability is at least $z$. The sum of failure probabilities for the length caps is at most $km/T\le1$. For the span caps on $L\le T$, only $L>t$ matters. Summing up to the last offending dyadic scale gives

$$
 \sum_{\rm blocks} r\,\mathbb P(L\le T,D>\epsilon r a)
 \le (C/a)\mathbb E[D\,1_{t<L\le T}]
 \le C(qm+1)/a .
$$

Here (6) and integrality control the exceptional part. Thus all caps hold with probability at least $\exp[-C(1+qF)]$ by $-\log p\le6(1-p)$ for $p\ge1/6$.

Under the caps, independence remains, and expectations of nonnegative quantities for single atoms increase by a factor at most six. The length requirements fail with probability at most $18/1000$ by Markov's inequality. Each $H1_{L\le t}$ has conditional mean at least $a$ and variance at most $t$ times that mean. For each complete prefix of $r=2^i b\le k/2$ atoms from either end the probability of height less than $ar/2$ is at most $4t/(ar)$. The sum is at most $16t/(ab)$. Monotonicity then gives $aj/4$ up to the midpoint and $aj/8$ beyond it.

For the squared spans the conditional expectation of

$$
 V=\sum_{\rm blocks}\sum_{i\text{ in block}}\frac{D_i^2}{r^2a^2}
$$

is at most $C(1+qF)$. In detail, the part $L\le t$ costs at most $Ctm/(ba^2)$ since $D^2\le tL$. The exceptional part of (6) costs at most $C/(ba^2)$. For the rest, sum $1/r$ over $r\ge D/(\epsilon a)$, giving at most $C a/D$ when $D>0$. The cost is at most $Cqm/a$. Thus with conditional probability at least $1/2$ all the length and height conditions hold and $V\le C'(1+qF)$.

Now randomize the sign of $x$ independently for each atom, preserving all these conditions. This gives the original conditional law by reflection symmetry. In a block put $d_0=\epsilon r a$. If $\sum D_i^2\le2d_0^2$, the probability of all boundary partial sums staying within $2d_0$ of the start is at least $1-\sum D_i^2/(4d_0^2)\ge\exp(-\sum D_i^2/(2d_0^2))$ by the independent centered maximal inequality (stop at the first exit and expand the final square). Otherwise split greedily into chunks of squared span sum at most $2d_0^2$. Each nonfinal chunk exceeds $d_0^2$, so there are at most $2\sum D_i^2/d_0^2$ chunks. On each, require that same bound relative to its start and that the net increment oppose the current displacement from the block start, allowing zero. By symmetry this costs at most a factor four per chunk. The running displacement is at most $2d_0$ at chunk ends and $4d_0$ at atom boundaries. In all cases include the interior of an atom at extra cost at most $d_0$ in displacement. Joint success has probability at least $\exp(-C V)$, absorbing $\epsilon^{-2}$ into $C$.

From the nearer end summing $5\epsilon r a$ over the blocks so far gives at most $15\epsilon a\max(b,j)$, including a possible first vertex of the next block. To estimate from the farther end, add the two half bounds for the total displacement and the nearer-end bound, at most $60\epsilon a j$ when $j\ge k/2$. Together with the height bound these imply (8). This proves the lemma. $\square$

## 4. Obtaining both turns from one bridge

**Lemma 4.** If $4b\le T/m$, there is a family of $4b$-atom bridges of mass at least an absolute positive constant with length at most $P=1000bm$. Each has a chosen maximum of $x$ between atom boundaries $b$ and $3b$ inclusive, at vertical distance at least $ab/2$ from each end.

*Proof.* Condition all $4b$ lengths to be at most $T$. This costs at most a factor $e^6$ as in Lemma 3. The first and last quarters have heights at least $ab/2$ except with conditional probability at most $8t/(ab)$, and the length restriction fails with probability at most $24/1000$.

For the transverse profile of a block, the maximum above its last value has the same law as the maximum above its first value. To see this, leave the mandatory initial up-step of an atom in place. Reverse the order of its remaining increments and negate their transverse components, keeping the reversed vertical increments unchanged. The suffix is a reversed path reflected in height within $[1,H]$, translated transversely. This is an involution preserving length, simplicity and all crossing counts up to reversal of the slabs above level one. It preserves atoms. Reverse the atom order too. The extra initial steps only duplicate transverse values, which do not affect maxima.

View the two halves outwards from the center. In each half the maximum of the near quarter relative to its far endpoint and the maximum of the far quarter relative to its near endpoint are independent and identically distributed by this symmetry. With probability at least $1/2$ the first is at least the second. The half-events are independent. Thus with probability at least $1/4$ some global maximum is in the two central quarters. Subtract the two preceding failure bounds and choose the earliest such maximum in the central quarters. $\square$

Set

$$
 K=\lfloor T/(4m)\rfloor,\qquad J=\lfloor K/(10^5 F)\rfloor .
$$

If $K<10^{14}b F^2$, then $T\le C m b F^2\le C t F^4$, already implying (7). Assume the opposite, so $J\ge K/(2\cdot10^5 F)$. Take two independent outer vertical bridges of Lemma 3, with any even atom counts in $[K,2K]$. Take a middle bridge with axial coordinate $x$ and transverse coordinate $y$ by interchanging coordinates in Lemma 3, with any even count $j\in[J,2J]$. On this bridge also impose the end length bounds with

$$
 l=\lceil100P/a\rceil\le J/8.
$$

Take independently the bridge of Lemma 4 and cut it at the chosen maximum. Use its first part as a turn before the middle bridge and its remaining part, with **only the $x$ increments negated**, as a turn after the middle bridge. Insert one extra $+x$ edge just after the middle bridge, before the second turn.

More explicitly, the order is

$$
 V_1\longrightarrow U_1\longrightarrow B\longrightarrow (+x)\longrightarrow U_2\longrightarrow V_2 .
$$

Here $U_1,U_2$ are the turns, $B$ the horizontal bridge. With the end of $V_1$ at $(0,0)$ in projection, let the first turn end at $c=(u,w_1)$, the middle end at $d=(u+R,w_1+h)$ and the second turn end at $Q=(u+R+1+u',w_1+h+w_2)$. Then $u,u'\ge0$, $w_1,w_2\ge ab/2$. All first-turn abscissae are at most $u$, all second-turn abscissae at least $u+R+1$. We have

$$
 R\ge aJ/8>100P,\quad |h|\le R/50+ab/1000,\quad
 P+1+2000Jm<aK/8.                                             \tag{9}
$$

**Simplicity and height.** The pair $V_1,U_1$ is simple by the vertical bridge property before splitting, as is $U_2,V_2$. The first turn and middle meet only at $c$ by strict horizontal departure. The extra edge separates the second turn even if the middle has several visits to its maximum $x$. The turns are disjoint. For the other possible contacts use (8).

* A common point of $V_1$ and $B$ with coordinates $(u+r,-s)$ would give $r\le s/50+ab/1000$ and $s+w_1\le r/50+ab/1000$, impossible. From $Q$ and $d$ the same calculation uses $w_2$ and the additional unit of horizontal separation.
* For $V_1$ to meet the second turn, its transverse excursion would be at least $R$ at depth at most $|h|+P$, contradicting (8)–(9). The reversed estimate separates $V_2$ from the first turn.
* At a contact of the two outer bridges their distances in height from the inner ends sum to at most $|h|$. Thus $R\le |h|/50+2ab/1000$, impossible.

The extra edge has only its two endpoints as lattice vertices. The entire intervening length between outer bridges is less than either outer height by (9). Hence the result is a vertical bridge, with strict initial and weak terminal extrema. No separation in the unused coordinate is needed.

## 5. Counting all reconstructions

The following detail prevents paying for every lattice vertex near a turn. We need a cut of a **whole** horizontal bridge, not just a maximum of a short piece.

Mark an integer time in the middle, at a multiple of $\lfloor J/8\rfloor$ between the boundaries after $\lceil j/3\rceil$ and $\lfloor 2j/3\rfloor$ atoms. Choose the first such multiple. It exists since every atom has positive length. All output lengths are at most $5000 K m$, so there are $O(mF)$ possible mark values. Fix the output and mark. From (8) the mark is horizontally at least $aj/32$ from both ends, and **all** vertices after it in $B$ have at least this progress from the start, by complete atom slabs. All vertices before it in $B$ are correspondingly far from the end.

Use $c,d$ also for the times of the two middle endpoints. Put $f=y-x$. On the prefix to the mark,

$$
 f(c)\le\max f\le f(c)+5P.
$$

Indeed on $V_1$ the value is at most its terminal value plus $ab/1000$, on the turn it varies by at most $P$, and at horizontal progress $r$ on $B$ it is at most $f(c)-49r/50+ab/1000$. On the suffix from the mark the analogous bounds are $f(d)-5P\le\min f\le f(d)$, using distance back from $d$, the extra edge, the second turn and $V_2$.

Compare any two possible starts $c_0<c_1$ for this output and mark. The latter is on the former middle before the mark. Since their $f$ values differ by at most $5P$, the horizontal progress is at most $10P$. By (8), $c_1$ lies within the first $l$ atoms of the former middle. Likewise, among two ends $d_0<d_1$ the earlier lies within the last $l$ atoms of the latter middle. In particular all candidate starts lie in a time window of length at most $1000lm$ by comparison with the earliest, and all candidate ends in one of that length by comparison with the latest.

Partition each time window into half-open intervals of width $ab/4$. There are $O(F^2)$ such bins since $l=O(bF)$. Inside a start bin take the earliest candidate $c_0$ and one of its decompositions. Every later candidate $c_1$ in the bin is an atom boundary of that same middle, for these reasons.

1. The segment from $c_0$ to $c_1$ belongs to the first turn in the $c_1$ decomposition since that turn has length at least $ab/2$. Thus its abscissae are at most $x(c_1)$.
2. After $c_1$ through the mark the abscissae are strictly larger by strict departure in the $c_1$ decomposition. Beyond the mark in the $c_0$ middle they stay larger since $aj/32>10P$.

In an end bin instead take the latest candidate $d_1$ and one of its decompositions. For an earlier $d_0$ the abscissae from the mark to $d_0$ are at most $x(d_0)$ by the $d_0$ decomposition. Those in the $d_1$ middle before the mark are smaller by the same depth bound. From just after $d_0$ through $d_1$ they are strictly larger than $x(d_0)$ by the extra edge and the second turn, whose length is at least $ab/2$. Hence $d_0$ is an atom boundary of the $d_1$ middle. This explains both the binning and the connector. Proximity in the $f$ coordinate alone would not imply a cut.

There are at most $l+1$ positions per bin, hence $O(bF^3)$ choices at each end. Having identified $c,d$, remove the middle and the connector. Reflect **all** remaining $x$ increments after the splice. The resulting vertical bridge is the concatenation of $V_1$, the original $4b$-atom bridge, and a reflected $V_2$. Its factorization is unique. The splice lies in the $4b$ atoms, so there are at most $4b+1$ possible starting boundaries for that block, which determine both outer pieces and the turns. Reflection of all remaining increments avoids having to guess where the second turn ends.

Thus the multiplicity per output is $O(m b^3 F^7)$, including marks. The input mass is at least $c_* K^2 J\exp[-C(1+qF)]$ by the two lemmas and disjointness of distinct atom counts. Output weight is the product weight times $z\ge1/6$. All outputs together without multiplicity have mass $O(K)$ by (5). Therefore

$$
 K^2\le C m b^3 F^8 e^{CqF},\qquad
 T^2\le C m^3 b^3 F^8 e^{CqF}\le C t^3 F^{14}e^{CqF}.
$$

This proves (7).

## 6. Two simultaneous unfoldings

We prove the speed estimate independently of (7), which we use later for renewal. Write

$$
 u=(1-\delta)v,\quad \tau=\delta/100,\quad 0<v\le1,\quad 0<\delta\le1/8 .
$$

Assume

$$
 B(3(1-\delta)u,n)\le e^{-n/R}\quad(n\ge1),\qquad R\ge1 .        \tag{10}
$$

Here $B$ is zero for speeds above one. Choose

$$
 D_0=\lceil C_0 R\log(eR)\rceil,\qquad
 S=10^6 D_0^3/(\tau v),\qquad t=\lceil C_1 S\log(eS)\rceil
$$

with sufficiently large absolute constants. A line in a projection $Z=y$ or $Z=y+\sigma x$ ($\sigma=\pm1$) means a half-integer level $a+1/2$ of index $a$. A single line is crossed exactly once. For $0\le a<W=Z_n$ this crossing is up and we call its starting time a cut in $Z$.

**Lemma 5.** For $n\ge t$ the following two weights are each at most $e^{-n/S}$.

* Atoms of length $n$ and height at least $un$.
* Vertical bridges of length $n$ and height $H\ge un$, with $w_0=\max_i|x_i|\le g/100$, $g=\tau vn$, for which **neither** diagonal has two single lines of indices

$$
 g\le a<b\le W-g,\qquad b-a\ge g .                              \tag{11}
$$

### Descent records and their cost

We detail the small-descent counting device of [the public 4D proof, §2](https://github.com/hmyuuu/OP/blob/main/problems/PC-090001-4d-saw-subballistic-bound/proof.md), using a last-crossing choice. For any nonsingle index $0\le r<W$, let $l$ be the arrival time of its last upcrossing. Take $i$ the last maximum of $Z$ on $[0,l-1]$ and $j$ the last minimum on $[i,n]$. Then $0<i<j<l$, $P=Z_i>r\ge Z_j=B_0$, and $(i,j]$ stays in $[B_0,P)$ while all times after $j$ are strictly above $B_0$. Indeed there was a previous upcrossing, $Z_{l-1}=r$, and all values from $l$ on exceed $r$. Use each distinct interval once. These intervals are disjoint since $i$ is a weak prefix maximum, none occurs on $(i,j]$ and $i$ determines $j$. In time order the troughs are strictly increasing by the last-minimum rule, and the peaks are nondecreasing. Write $d=P-B_0$. The level intervals $[B_0,P)$ cover all the indicated nonsingle indices.

For a selected descent, negate the $Z$ increments on $(i,j]$. Axially, negate the $y$ increments. Diagonally, on increments $(\Delta y,\Delta x)=(a',b')$ use $(-\sigma b',-\sigma a')$, preserving the other coordinate. This is a lattice isometry on the selected piece, followed by a translation of the suffix. The three ranges in $Z$ are at most $P$, in $(P,P+d]$ and above $P+d$, respectively, assigning joins to earlier parts. Thus the path remains simple. The vertical addition at an interior time $r'$ is $2(P-Z_{r'})$ axially and $P-Z_{r'}$ diagonally, between zero and the addition at the end of the descent. The walk stays a vertical bridge. For several intervals work in increasing time order. Later records are translated by $2d$ in $Z$ and retain their prefix bounds since the new middle reaches only $P+d$. Their other bounds persist.

Suppose an integer interval $[l_0,l_1)\subset[0,W)$ has no single lines. Let $J_0$ count distinct records with $d\le D_0$ whose level intervals lie wholly in it. For fixed $n,l_0,l_1,Z$, summing over all such vertical bridges,

$$
 \sum_\omega z^n\binom{J_0}{p}\le(25D_0^2)^p\quad(p\ge0).        \tag{12}
$$

Select $p$ such descents. At each operation expand the gap's right endpoint by $2d$. Crossing counts below $B_0$ and at or above $P$ persist, the latter shifted by $2d$, since they occur only on the prefix and suffix respectively. Thus at most $3d$ singleton lines can be added to the gap, all in $[B_0,P+2d)$. The two lines of current indices $P,P+d$ are single by strict separation. Subsequent operations preserve them since the next translated trough exceeds $B_0+2d=P+d$. Thus all $2p$ marked lines are among the first $3D_0p$ single lines of index at least $l_0$ in the output (or all if fewer). This needs no encoded upper endpoint. Specifying the marks in order gives the cut times in successive pairs and inverts the transformations. There are at most $\binom{3D_0p}{2p}\le(3eD_0/2)^{2p}$ choices for positive $p$. The output bridge weight at length $n$ is at most one. This proves (12).

Summing (12) with factors $(100D_0^2)^{-p}$ bounds the weight with $D_0 J_0>g$ by $2\exp[-g/(200D_0^3)]$, using $\log(1+x)\ge x/2$ for $0\le x\le1$. Union over three directions and at most $(n+1)^2$ gaps per direction. On the remaining bridges each such gap is covered by the large records ($d>D_0$) except for at most $g+2D_0$ indices. Indeed a small record straddling a boundary covers only indices within $D_0$ of it.

### Large records in two directions

For an axial atom use the gap $[1,H)$. The total large drop is at least $H-1-g-2D_0$. Unfold all large records. The new height is at least $3H-2-2g-4D_0$.

For the second class of Lemma 5, $W>2g$ in each diagonal. If (11) fails, removing the two end strips and the span of all remaining single indices leaves at most two gaps of total length at least $W-3g-4$. In each direction the distinct large records therefore have total drop at least $W-5g-4-4D_0$. This uses coverage of the union, so a record meeting both gaps need not be counted twice.

**Unfold both families on the same bridge.** Each change of increments for $y+x$ leaves every increment of $y-x$ unchanged and conversely. In the two projected coordinates the maps simply change one sign. Thus even when the time intervals of the two families overlap, the second list is still a valid record list on the intermediate vertical bridge. Simplicity and the vertical bridge property follow after each operation. The two height gains add. Since the original final projections sum to $2H$, the new height is at least

$$
 3H-10g-8-8D_0 \ \ge\ 3(1-\delta)un .
$$

The same lower bound holds in the axial case. Here $g\ge 10(D_0+1)$ for $n\ge t$, and $3\delta u n\ge 262g$.

For each of at most two lists there are at most $2n/D_0$ distinct time endpoints. We use one ordered endpoint list per direction, including an empty list if needed. In each list consecutive pairs specify the time intervals. With those data invert the transformations in reverse family order. No separation between lists is required. Per list the number of choices is at most

$$
 \sum_{r\le2n/D_0}\binom nr
 \le (eD_0/2)^{2n/D_0}\le e^{n/(4R)} ,
$$

by weighting the binomial sum at $2/D_0$ and choosing $C_0$ large. Thus by (10) each remaining class has weight at most $e^{-n/(2R)}$. Adding $6(n+1)^2\exp[-g/(200D_0^3)]$ proves Lemma 5. Indeed $g/(200D_0^3)=5000n/S$, $S\ge 10R$, and for $n\ge C_1 S\log(eS)$ the polynomial prefactor is at most $e^{10n/S}$ by increasing $C_1$.

### Exchanging coordinates on the remaining bridges

For fixed $n,\sigma$ choose the lexicographically first pair in (11) whenever it exists. Let $i,j$ be its cut times. On $(i,j]$ use $(a',b')\mapsto(\sigma b',\sigma a')$ in $(y,x)$. This preserves the entire projection $Z=y+\sigma x$. Its three ranges are at most $a$, in $(a,b]$ and above $b$ with joins assigned as before. Thus simplicity holds and the same rule on the image recovers the input. This is the diagonal exchange of [the 4D proof, §6](https://github.com/hmyuuu/OP/blob/main/problems/PC-090001-4d-saw-subballistic-bound/proof.md).

The unchanged prefix has height at most $a+w_0$. The transformed middle stays within $3w_0$ of $a$, since its height is $a-\sigma x_i+\sigma(x_r-x_i)$. The suffix gains $-(b-a)+2\sigma(x_j-x_i)$ vertically. Its new heights are at least $a-5w_0>0$ and the endpoint is at least $a+g-5w_0>a+3w_0$, remaining highest on the suffix. This gives a vertical bridge with signed transverse endpoint at least $b-a-5w_0>g/2$. For both possible signs together this length-preserving map has multiplicity at most two.

## 7. From a stable truncation to the speed bound

The same cutoff $t$ works for both an individual fast atom and the obstruction to diagonal exchange. When the length tail is small at a nearby truncation, a putative high mean speed would produce many tall narrow bridges. Lemma 5 would then force too many wide bridges. When every tested tail is large, the truncated length mean grows fast enough to pay for the tilt directly. By Lemma 5 and (4), increasing $C_1$ if necessary,

$$
 \mathbb E[H e^{L/t}1_{\{L>t,\ H\ge uL\}}]\le1/6,\qquad
 \mathbb E[(H^2+D^2)1_{\{L>t,\ \max(H,D)>12vL\}}]\le1 .         \tag{13}
$$

Indeed the first sum is bounded by $\sum_{n>t}n e^{-n/(2S)}$. For the second use either coordinate in (4) and $12vn/(n+2)\ge 3(1-\delta)u$ for $n\ge1$. The bound is $4 z^{-2}\sum_{n>t} n^2\exp(4\sqrt{n+2}-(n+2)/R)$, at most one since $t\ge64R^2$ and $C_1$ can be large. Both estimates use $\sum_{n>t} n^p e^{-n/(2r)}\le C_p r^{p+1}e^{-t/(4r)}$ for $p=1,2$, $r\ge1$, by geometric summation.

Put $\epsilon=\delta/10^6$, $s_0=\lceil t/v^2\rceil$. Call $s\ge s_0$ stable if $s\mathbb P(L>s)\le\epsilon^{12}M(s)$. We claim that at any such scale

$$
 A(s)\le (1-\delta/2)v M(s).                                  \tag{14}
$$

*Proof.* Suppose the reverse strict inequality holds. Set $N=s\epsilon^{-6}$, $k_0=N/M(s)\ge\epsilon^{-6}$. In independent atom samples retain length, height and net transverse increment only for $L\le s$, setting all three to zero otherwise. Their means are $C_s=M(s)-s\mathbb P(L>s)$, $A(s)$ and zero, by symmetry. The length second moment is at most $sM(s)$. Each height and transverse second moment, even using $D$ for the latter, is bounded by $200v^2sM(s)$. Indeed lengths at most $t$ contribute at most $tM(s)$, then use (13) and $L^2\le sL$ up to $s$.

Up to $\lfloor100k_0\rfloor$ atoms the following hold jointly except with probability at most $10^{-9}$.

* No length exceeds $s$.
* All prefix length sums differ from the corresponding multiples of $C_s$ by at most $\epsilon N$. Height sums differ from multiples of $A(s)$ by at most $\epsilon vN$.
* All transverse partial sums are within $\epsilon vN$ of zero, and every individual transverse span is at most $\epsilon vN$.

The first failure probability is at most $100\epsilon^6$ by stability. The centered maximal inequality used in Lemma 3 and the union bound on squared spans give total remaining failure probability at most $(100+3\cdot20000)\epsilon^4$. The full transverse width from the root is thus at most $2\epsilon vN$.

For every integer $k_0\le k\le1.01k_0$ the resulting bridges have, on success, length $n\in[0.9N,1.1N]$, height at least $(1-\delta)vn$ and width at most $\tau vn/100$. Indeed $n\le kM(s)+\epsilon N$ and $H\ge(1-\delta/2)vkM(s)-\epsilon vN$. Summing over disjoint atom counts gives mass at least $0.009k_0$. The second exceptional class of Lemma 5 costs less than $0.001k_0$ since $\sum_{n\ge t}e^{-n/S}<0.001$ for $C_1$ large. Exchanging coordinates therefore produces weight at least $0.004k_0$ in vertical bridges of length at most $2N$ with absolute transverse endpoint at least $0.4\tau vN$.

But the first $100k_0$ possible counts contribute at most $100\cdot10^{-9} k_0$ to this output by the same success event. For $k>100k_0$ the probability of fitting in $2N$ is at most

$$
 e^2(\mathbb E e^{-L/N})^k\le e^{2-k/(2k_0)}
$$

since $M(N)\ge M(s)$. Its sum is at most $4e^{-48}k_0$. This contradiction proves (14).

### Tilt and iteration

Take

$$
 J_*=\lceil 10\epsilon^{-12}\log(100/(\delta v))\rceil,\qquad
 s_* =2^{J_*}s_0,\qquad T=100s_*/(\delta v),\quad w=(1-\delta/4)v.
$$

We prove $\mathbb E e^{(H-wL)/T}\le1$.

If any $s=2^j s_0$, $0\le j\le J_*$, is stable, the short part has

$$
 \mathbb E[(H-wL)1_{L\le s}]\le -(\delta v/5)M(s)
$$

by (14) and $C_s\ge(1-\epsilon^{12})M(s)$. For $L\le s$ use $e^x-1\le x+x^2$ for $|x|\le1$. The quadratic error is at most $s M(s)/T^2$. For $L>s$ the positive part of $e^{(H-wL)/T}-1$ is bounded in expectation by $T^{-1}\sum_{n>s}n e^{-n/(2S)}$ using Lemma 5. This is at most $\delta v/(100T)$ by the same geometric estimate, since $s\ge t$ and $1/S\le\delta v$. These errors fit within the negative term as $M(s)\ge1$.

If none is stable, then $M(s)-M(s/2)\ge(s/2)\mathbb P(L>s)>\epsilon^{12}M(s)/2$ at each tested scale. Hence $M(T)\ge M(s_*)>100 M(t)/(\delta v)$ by multiplication. Now

$$
 e^{(H-wL)/T}-1
 \le -(1-e^{-(w-u)L/T})+T^{-1} H e^{H/T}1_{H\ge u L}.
$$

The subtracted expectation is at least $(w-u)M(T)/(2T)$ by monotonicity and $1-e^{-x}\ge x/2$ on $[0,1]$. The positive expectation is at most $(e+1)M(t)/T$ by (13). This proves the tilt in both cases.

Induction on length by the first atom shows that the total weight of length-$n$ bridges tilted by $e^{(H-wn)/T}$ is at most one, starting with the empty bridge. Consequently $B(v,n)\le e^{-n/R'}$ with $R'=4T/(\delta v)$. Writing $r=\log R$, the definitions give

$$
 \log R'\le 3r+C\left(\log(2+r)+\delta^{-12}\log(100/(\delta v))\right).
$$

Indeed $\log D_0\le r+\log(1+r)+O(1)$, and the only leading power of $R$ is the cube in $S$. The logarithm in $t$, the dyadic search and the factors of $1/(\delta v)$ contribute to the displayed error.

Start with speed $v_0=2$ and rate denominator one. At step $j\ge1$ take $\delta_j=(j+3)^{-2}$ and $v_j=v_{j-1}/[3(1-\delta_j)^2]$. Then $v_1<1$ and $v_j\asymp3^{-j}$ by convergence of $\sum\delta_j$. Apply the preceding recursion. The successive logs grow at most exponentially since $\log(2+r)\le1+r$ and the other errors are $O((1+j)^{25})$. Thus $\log(2+r)=O(1+j)$ along this sequence. Divide by $3^j$ and sum the summable errors to obtain $\log R_j\le C3^j$. For $v_j\le v<v_{j-1}$ use monotonicity and $v_{j-1}\le3v_j$. This proves (2).

## 8. Contour time and tightness

For any $\theta<1$ with $\theta>1/2$, (2) and (4) imply that walks of length $h$ with some coordinate span greater than $C_\theta h/(\log h)$ have weight at most $e^{-2h^\theta}$ for all large $h$. Indeed the speed in (4) is at least $C_\theta/[2(\log h)]$. Increase $C_\theta$ so that the power $1-C(2/C_\theta)$ in the negative exponent exceeds $\theta$. Sum over three directions.

Choose $\gamma/\beta<\theta<1$. Split a walk at $i,j$ and drop all avoidance conditions between the three pieces. The two outside pieces have combined critical mass at most $z^{-4}e^{8\sqrt{n+2}}$ by §2. Divide by $c_n z^n\ge1$ and sum over at most $(n+1)^2$ pairs of length $h=j-i\ge n^\beta$. Since $\beta\theta>\gamma$ and $\log h\ge\beta\log n$, this proves (1) after norm conversion.

Write $Y_n=X^{(n)}/s_n$. On the event of (1), at separations $r\ge 3 n^{\beta-1}$, interpolating between vertex pairs gives $|Y_n(t+r)-Y_n(t)|\le C' r$. At smaller separations the deterministic bound is $(\log n) r$. The short-range Hölder quotient of order $\alpha<1$ is at most $(\log n)(3 n^{\beta-1})^{1-\alpha}=o(1)$. For fixed $\alpha$ apply this bound also at any intermediate exponent $\alpha<\alpha'<1$. Bounded $\alpha'$-Hölder balls with value zero at the origin are relatively compact in the little $\alpha$-Hölder norm by uniform compactness and the small-increment bound. Here “little” means the Hölder quotient tends uniformly to zero at small separations. The finitely many initial laws have finite support. This gives tightness. For any fixed positive rational separation and rational starting time the Lipschitz inequality holds with probability tending to one. Closedness and then continuity give the stated support for any limit, fixing e.g. $\beta=3/4$, $\gamma=2/3$. Tightness and scalar multiplication give the larger-scale assertion.

## 9. Critical renewal consequences

Use (2) and (4) again with $t=\lfloor\sqrt T\rfloor$ and $q=C_3/(\log T)$. For large $T$ this lies in $(0,1)$, and (6) holds for $C_3$ sufficiently large by the same span tail as in §8 for all $n>t$ (use $\log n\ge(\log T)/2$). By (7),

$$
 \tfrac12\log T\le C+14\log F+C q F .
$$

If $F\ge(\log T)^2$ the desired bound below follows directly. Otherwise $\log F=O(\log\log T)$, and so

$$
 M(T)\ \ge\ c\,(\log T)^2 A(\lfloor\sqrt T\rfloor).     \tag{15}
$$

Use $A\ge1/6$ and (5) to obtain the first bound of (3). This part also gives a bound on **any** renewal window of integer width $h\ge3$,

$$
 \sum_{k=r}^{r+h}u_k\le\sum_{k=0}^h u_k
 \le Ch/(\log h)^2.
$$

For the first inequality condition on the first renewal at or after $r$ and restart there.

For the pointwise assertion alone we use [arXiv:1305.1257v2, Definitions 3.1–3.2 and (3.1)](https://arxiv.org/pdf/1305.1257v2#page=7). The input is the shell construction with two interchangeable patterns of length difference two in a fixed cube, and the pattern theorem giving exponentially small uniform probability that either pattern occurs fewer than $\epsilon_* n$ times, for a constant $\epsilon_*>0$. Both fillings cover the cube boundary and have identical endpoints. Thus replacing a slot preserves the bridge condition. In particular, minimum and maximum levels in the slot stay fixed, and any visit to the initial minimum must be on the boundary, whose vertices are all visited. If the root is in the slot it is the same fixed starting vertex. All slot choices in a bridge shell therefore give bridges.

The exceptional length-$n$ weight is exponentially small by §2. On each remaining shell, let $p,r\ge\epsilon_* n$ be its short and long counts at length $n$. Changing the long count by $i$ changes the shell weight to

$$
 W_i={p+r\choose r+i}z^{n+2i},\qquad
 W_{i+1}/W_i=z^2(p-i)/(r+i+1).
$$

If the ratio at zero is at least one, use the positive direction. Otherwise use the negative direction, whose first ratio is greater than one. In either direction successive log ratios change by $O(1/n)$ up to $\lfloor\sqrt n\rfloor$ steps since both counts remain at least $\epsilon_*n/2$. Thus every such weight in that direction is at least $e^{-C}W_0$. Summing within disjoint shells gives

$$
 u_n\le e^{-cn}+\frac C{\sqrt n}
 \sum_{|j-n|\le 2\sqrt n}u_j .
$$

The renewal window bound proves the second part of (3).

## 10. Random windows and limiting velocities

**Uniformity in the surrounding length.** Fix $1/2<\eta<\beta<1$. Call an $h$-step segment bad if the estimate (1) within that segment fails with $n$ replaced by $h$ and a sufficiently large fixed constant. Its critical mass as a standalone walk is at most $e^{-h^\eta}$ for all large $h$. Indeed use Theorem 1 with an exponent strictly between $\eta$ and $\beta$, and absorb $c_hz^h\le z^{-2} e^{4\sqrt{h+2}}$. We claim

$$
 \sup_{n\ge h}\mathbb P(\text{segment at }I\text{ is bad})\le C h^{1-2\eta}. \tag{17}
$$

All probabilities include the independent root when applicable. The full walk need not induce the uniform law on a segment.

Let $p=\lceil A n/h^{2\eta}\rceil$ with a sufficiently large fixed $A$. For large $h$ we have $p\le n/h$ (if $An/h^{2\eta}\le1$ use $p=1$). If there are more than $(p-1)h$ bad starting indices, greedy selection from left to right yields $p$ bad segments with disjoint step sets. Ignore avoidance between the $p$ segments and the $p+1$ complementary gaps. By (4) or the unrestricted bound before (4), summing over ordered start sets costs in probability at most

$$
 {n\choose p}\exp\{C\sqrt{np}-p h^\eta\}\le e^{-p h^\eta/2}.
$$

Indeed the square roots of the gap lengths plus two under each radical sum to at most $\sqrt{(p+1)(n+2p+2)}$, and $c_nz^n\ge1$. Now $\log(en/p)=O(\log h)$ and $\sqrt{n/p}\le h^\eta/\sqrt A$. If $p=1$ this bounds any bad segment. Otherwise $n\ge 2h$ for large $h$, and $(p-1)h/(n-h+1)\le2A h^{1-2\eta}$. This proves (17).

Apply the interpolation argument of §8 at length $h$. It gives uniform tightness and the Lipschitz support assertion. It also gives bounded moments of every fixed positive order of the supremum norm, uniformly in $n\ge h$, since on the exceptional event the deterministic bound is $(\log h)$. In particular these suprema and their squares are uniformly integrable.

**Straightness for random dyadic lengths.** For a fixed walk write $Y_i=X_i/s_n$ and set

$$
 W_{i,h}=\frac nh(Y_{i+h}-Y_i),\qquad
 E_h=\frac1{n-h+1}\sum_{i=0}^{n-h}|W_{i,h}|_2^2 .
$$

We always have $|W_{i,h}|_2\le(\log n)$. For $h\ge n^{r_0}/2$ the preceding moment estimate gives $\mathbb E E_h=O_{r_0}(1)$, by changing the logarithmic normalization. For even $h$, the squared difference of the two half-slopes satisfies

$$
 \frac14\mathbb E_I |W_{I,h/2}-W_{I+h/2,h/2}|_2^2
 = E_{h/2}-E_h +O((h/n)(\log n)^2).                       \tag{18}
$$

The expectation here is just over the uniform root at length $h$. The parallelogram identity gives the average of the two half-energies minus $E_h$ exactly. Each half uses a uniform starting interval missing at most $h$ indices from the length-$h/2$ sampling interval, which gives the stated error for $h\le n^{r_1}$. Average (18) over the walk and $k$. The energy difference telescopes, leaving $O(1/\log n)$ by the endpoint bounds. The average error tends to zero.

At any fixed dyadic subdivision level $j$, use the same argument with lengths $h/2^j$ and the correspondingly shifted range of integers $k$. The endpoint moment bound still holds with a constant depending on $j$. For any fixed child interval the starting index $I+l h/2^j$, $0\le l<2^j$, is uniform on a subinterval again missing at most $h$ indices. The same $O((h/n)(\log n)^2)$ error suffices. Thus on every fixed dyadic interval the difference of its two half-slopes tends to zero in mean square. Slopes in $Z_{n,h}$ equal these $W$ slopes times $(\log h/\log n)\le1$. In every joint limit the continuous zoom curve therefore has the midpoint property on all dyadic intervals simultaneously. It starts at zero and is linear by continuity. Its Lipschitz bound gives bounded $V$.

**Identification of the conditional mean.** The law of $I/n$ given $h$ tends uniformly in the allowed lengths to uniform measure on $[0,1]$, by a Riemann sum and $h/n\to0$. The values $\lambda=\log h/\log n$ are equally spaced in $[r_0,r_1]$ with mesh tending to zero. Independence from the walk gives the asserted product marginal in any joint limit.

For a smooth compactly supported test function $\phi$ on $(0,1)$, conditional on the walk and $h$ one has

$$
 \mathbb E_I[\phi(I/n) Z_{n,h}(1)]
 =\lambda\frac1{n-h+1}\sum_{i=0}^n Y_i
    \frac{\phi((i-h)/n)-\phi(i/n)}{h/n}
 =-\lambda\int_0^1\phi'(t)\frac{X^{(n)}(t)}{s_n}\,dt+o(1).
$$

Extend $\phi$ by zero. For large $n$ there are no boundary terms. The error is uniform by the deterministic $(\log n)$ bound on both the supremum and the Lipschitz constant of the interpolated $Y_i$, since $h/n\le n^{r_1-1}$. Multiply by any bounded continuous test function of $(X^{(n)}/s_n,\lambda)$ and take a joint limit. Uniform integrability above (also with $h=n$) justifies taking expectations. The limit $Y$ is Lipschitz, so integration by parts gives $\int\phi Y'$, with any measurable difference-quotient version extended by zero off differentiability points. Since $U$ is independently uniform, these product tests give (16) by uniqueness of finite measures. A nonconstant absolutely continuous path has nonzero derivative on a set of positive measure. This proves the last implication of Theorem 3.

## 11. What the computations cover

The accompanying verifier uses finite integer and rational checks of the combinatorial operations, reconstruction, bounds on constants and the exponent comparison. It does not evaluate $\mu$, estimate any asymptotic by fitting data, or certify the infinite probability argument. Sections 2–10 supply the mathematical proof. The estimates make no claim about the predicted exponent near $0.5876$ or about uniqueness, rotational invariance or simplicity of any continuum limit.
