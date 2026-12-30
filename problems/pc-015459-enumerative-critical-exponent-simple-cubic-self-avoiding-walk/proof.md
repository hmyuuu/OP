# A power improvement for counting simple-cubic self-avoiding walks

**PC-15459 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and idea

Work on the nearest-neighbour graph of $\mathbb Z^3$. Count step words from the origin, with all vertices distinct, no restriction on the endpoint and no quotient by symmetries. Write $c_n$ for their number. A bridge has first coordinates $x_i$ satisfying
$0<x_i\le x_n$ for $1\le i\le n$. Let $b_n$ count bridges and set $c_0=b_0=1$.
Use natural logarithms.

**Theorem.** For a finite absolute $C$ and all $n\ge 2$,

$$
 \mu^n\exp\{-C(n\log n)^{7/19}\}
 \ \le\ b_n\ \le\ \mu^n\ \le\ c_n
 \ \le\ \mu^n\exp\{C(n\log n)^{7/19}\}.                 \tag{1}
$$

Here $\mu=\lim c_n^{1/n}$. Indeed $c_{a+b}\le c_ac_b$ by cutting. Dividing a large integer into blocks of size $a$ and a bounded remainder shows that the limit equals $\inf_{a\ge1}c_a^{1/a}$. Also $3\le\mu\le 6$ by positive steps and unrestricted steps. Concatenating bridges puts each new vertex strictly above the previous terminal level. Thus $b_n^j\le b_{jn}\le c_{jn}$, proving the middle inequalities.

The comparison point is the classical $O(n^{2/5}\log n)$ upper bound on $\log(c_n/\mu^n)$ in three dimensions, recorded in [the 2019 survey, §2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6364616/) and [the historical review, Theorem 5.1(b)](https://link.springer.com/article/10.1007/s00440-021-01046-4). The gain in the power of $n$ is $3/95$. The argument below is self-contained. It uses the classical ideas of unfolding and of translating a bridge and erasing intersections. See [the 1964 paper, *On the Number of Self-Avoiding Walks. II*](https://doi.org/10.1063/1.1704216) for the latter method.

The proposed new step is to realize a large three-dimensional translation by a family of connecting walks with a controlled total weight. We measure a family by summing $\mu^{-\text{length}}$ over its members. A single straight route of length $s$ costs order $s$ in the negative logarithm of this weight. We build routes from independent bridge pairs at a cost of order $s/u$ and length at most order $su^4$, plus short straight portions. The extra length could create too many intersections near the starting point. We build the translation in stages, so each long stage already starts at a location spread over a three-dimensional box. This is why the connector itself can be included in the intersection estimate.

For orientation, ignore logarithms and let $R$ be the budget for both marks and entropy loss. After at most $R$ long branches there is a bridge of length at most $n/R$, or the walk is exhausted. At displacement scale $H$ the expected number of hits from this bridge is of order at most $n^2/(RH^3)$. A last connector stage with $u=H/R$ gives a bound of order $nH^2/R^4$ for its own hits. Equating both expressions to $R$ gives $R=n^{7/19}$ and $H=n^{8/19}$. Sections 3–5 give the actual parameters and account for all stages, marks and lengths.

## 2. A supply of bridges with specified endpoints

A strict half-space walk has $x_i>0$ for $i>0$. The empty walk is allowed. Cut a nonempty such walk at the **last** visit to its maximum first coordinate. Its prefix is a bridge, and its tail, translated to zero and reflected in $x=0$, is a strict half-space walk of span strictly smaller than the height of the bridge. Here span means the maximum first coordinate in the normalized half-space walk. Repeat. In the original word the successive branches point alternately in the positive and negative first-coordinate direction. Reflect the negative branches in their starting planes. Their concatenation is a bridge of height equal to the sum of the strictly decreasing positive branch heights.

Given the list of heights we can undo this. For the unfolded bridge take the last visit to each partial sum of heights. These are the cuts because all subsequent vertices are strictly higher. Alternating the signs recovers the word.

For an unrestricted walk cut at the last global minimum of $x$. Translate both arms to this vertex, reading the left arm backwards. Prepend one positive first-coordinate step to the reversed arm, translating that arm to follow the step. Both arms are now strict half-space walks. The right arm can be empty. Unfold each and concatenate, obtaining a bridge one step longer. Given the original cut time and the two lists, split after the first arm's known length and invert as above. The same construction works after permuting the axes.

The number of ordered pairs of strictly decreasing lists with combined sum $h\ge1$ is at most
$$
 e^{th}\prod_{i\ge1}(1+e^{-ti})^2
 \le \exp(th+2/t) = \exp(3\sqrt h),\qquad t=h^{-1/2}.
$$
The inequality uses $\sum_{i\ge1}e^{-ti}=1/(e^t-1)\le 1/t$. In particular for $L\ge1$,
$$
 b_L\ge c_{L-1}/(L e^{3\sqrt L})\ge\mu^L e^{-100\sqrt L}.          \tag{2}
$$
Here one sums the preimage bound over output bridges, using their actual heights $h\le L$. The last inequality also holds for $L=0$.

**Block lemma.** For every integer $u\ge1$, put $L=u^6+1$. There exist a height $h\ge u^2$, a transverse displacement $v\in\mathbb Z^2$, and a family $\mathcal B$ of bridges of length $L$ ending at $(h,v)$ with
$$
 |\mathcal B|\mu^{-L}\ge e^{-100\sqrt h}.                      \tag{3}
$$

*Proof.* A walk of length $L-1$ visits $u^6+1$ vertices. If each coordinate range were smaller than $u^2$, the bounding box would contain at most $u^6$ vertices. By symmetry at least a third of all walks have first-coordinate range at least $u^2$. Apply the preceding two-arm construction in this coordinate. One arm reaches the original maximum from the minimum, so the unfolded height is at least $u^2$. There are at most $L(2L+1)^2$ possible endpoints. Some endpoint class accounts for at least $c_{L-1}/[3L(2L+1)^2]$ inputs. Its preimage multiplicity per output is at most $L e^{3\sqrt h}$. Thus the weight is at least
$$
 [3\mu L^2(2L+1)^2]^{-1} e^{-3\sqrt h}.
$$
Since $L\le2h^3$, the denominator before the exponential is at most $2592h^{12}$, whose logarithm is at most $8+12\log h\le 20\sqrt h$. This proves (3). $\square$

Use two **independent** members of this class in sequence, reflecting both transverse coordinates of the second. This gives displacement $(2h,0,0)$ and weight at least $e^{-200\sqrt h}$. The pair stays within transverse sup distance $L$ of the axis. For the first half use distance from its start and for the second use distance from its end. A string of pairs stays in the same tube. The fixed cut lengths and reflection make this construction injective. The words in a pair need not coincide.

## 3. A connector with random displacement

Fix an integer $k\ge16$ and set
$$
 X=2^k,\quad n\le X^{19}/k,\quad r=\lceil X^7/k\rceil,\quad
 M=X^{12},\quad H=X^8,\quad s_j=X^6 2^j\quad(0\le j\le 2k).
                                                               \tag{4}
$$
In particular $s_{2k}=H$. We use $n$ as an upper bound for the input length. All walks in concatenations are translated to start where the preceding one ends. A weight at fixed length $q$ means cardinality times $\mu^{-q}$.

For each stage of scale $s=s_j$ choose its displacement $(a,b,c)$ uniformly over the integer box
$$
 [32s,33s)\times[16s,17s)\times[16s,17s).
$$
Use independent choices across stages. The four successive runs, specified by axis and distance, are
$$
 (x,16s),\quad (y,b),\quad (z,c),\quad (x,a-16s).
                                                               \tag{5}
$$
At stage zero use straight runs. For $j\ge1$ set
$$
 u=u_j=2^{\max(0,\lceil(3j-2k)/4\rceil)}.
$$
This rounds $X(s/H)^{3/4}$ up to a power of two with minimum 1. Use the class (3) for this $u$, fixing it before choosing displacements. We have $L=u^6+1\le 2X^6\le s$.

In a run of distance $d\in[16s,17s]$, permute the pair construction to point along the run. Use $3L$ straight steps, then
$$
 m=\left\lfloor(d-6L)/(2h)\right\rfloor
$$
pairs, then $d-3L-2hm$ straight steps. The final straight stretch has length in $[3L,3L+2h)$. Select all block words uniformly and independently conditional on the displacement. Each run has fixed length for fixed displacement.

**Geometry.** A run is simple by the bridge inequalities. Its projection onto its axis stays between the two ends. Off the straight end stretches its axial distance from either end is at least $3L$, and its transverse sup distance from the axis is at most $L$. For two consecutive perpendicular runs any intersection must be within axial distance $L$ of the corner on each run, hence on both straight stretches. They meet only at the corner. The first and third runs are separated in $y$ by at least $b-2L$, the first and fourth by at least that much in $y$, and the second and fourth by at least $c-2L$ in $z$. Both middle runs stay in $16s-L\le x\le16s+L$. Thus each stage is a bridge in $x$ with its start the unique minimum and its end the unique maximum. The same conclusions hold for the straight stage zero. All stages together give a simple bridge $P$. For fixed stage displacements the resulting law is uniform over the words, since every cut length is determined and every block choice recoverable.

**Length and weight.** A run has at most $8L$ straight steps and length at most
$$
 dL/h+8L\le42s u^4.
$$
In particular the stage length $q_j$ is at most $200s_j u_j^4$ for $j\ge1$, and $q_0\le67s_0$. The connector length $Q$ satisfies
$$
 Q\le400X^{12}                                                   \tag{6}
$$
by $u_j\le X$ and $\sum s_j<2H$. By (3) the negative log weight per stage is at most
$$
 4\cdot 200\sqrt h\,\frac{17s}{2h}+32L\log\mu
 \le 6800s/u+64L.
$$
The initial stage costs at most $134X^6$. Since $s_j/u_j\le X^7(s_j/H)^{1/4}$, its sum over $j\ge1$ is at most $7X^7$ by $2^{-1/4}<6/7$. Also $\sum_{j\ge1}L_j\le4kX^6$. Hence for **every fixed displacement sequence** the family of connectors has weight at least
$$
 \exp(-50000X^7).                                                \tag{7}
$$

## 4. Including the connector in the intersection count

Let $T$ be any strict half-space walk of length at most $n$, possibly empty. Let $B$ be a bridge of positive length at most $M$ whose height dominates the span of $T$ (empty span zero). Form the word
$$
 W=T\,P\,B.
$$
The suffix $PB$ is simple. All vertices after the origin of $W$ have positive first coordinate, and the endpoint is a maximum, by the height assumption. The only possible repetitions are between $T$ and $PB$. Count as $J$ all pairs of equal sites between the two, including even the common joint. We can overcount by including the end of each stage again at the start of the next one.

Stage zero contributes at most $67X^6+1$ hits by simplicity of $T$. For $j\ge1$, condition on everything except the displacement and internal choices of **stage $j-1$**, using stage words in their own local coordinates. Each vertex of stage $j$ is a fixed vector plus the omitted displacement. The omitted word has no effect on its relative position. Thus its chance of equalling a specified vertex of $T$ is at most $s_{j-1}^{-3}$. Apply the same reasoning to $B$ using the final displacement. This does not require independence of hits within or across stages. It gives
$$
 \mathbb E J\le67X^6+1+
 1608(n+1)\sum_{j=1}^{2k}\frac{u_j^4}{s_j^2}
 +(n+1)(M+1)H^{-3}.                                             \tag{8}
$$
Indeed $q_j+1\le201s_j u_j^4$ and $s_{j-1}=s_j/2$. The sum is at most
$$
 \sum_{j\ge1} X^{-12}4^{-j}+
 \frac{16X^4}{H^3}\sum_{j=1}^{2k}s_j
 \le33 X^{-12},
$$
since $u_j^4\le 1+16X^4(s_j/H)^3$. Consequently $\mathbb E J\le107000 X^7/k$, using $n+1\le 2X^{19}/k$ and $k\le X$. By Markov's inequality $J\le220000r$ with probability at least $1/2$. There is a **fixed** sequence of displacements for which at least half the block words succeed. Fix one such sequence for each input pair, for instance the first in lexicographic order. All its successful connectors have a common length $Q$ and together have weight at least
$$
 \tfrac12\exp(-50000X^7).                                        \tag{9}
$$
Only this existence and weight statement will be used. In particular no probability of guessing a successful displacement sequence is charged in (9).

## 5. Erasing intersections and retaining all the information

First consider one successful word $W$. Read it in order, keeping a stack of distinct vertices starting at the root. When a step returns to a vertex of the stack, save the simple closed subword from that occurrence through the new step and truncate the stack to that occurrence. Record the retained vertex's index in the then current stack. The saved subword may have length two. Each erasure uses a new arrival which repeated an earlier site in $W$, so there are at most $J$ erasures. The final stack is a bridge, since it is a simple subsequence with the same extreme endpoints and nearest-neighbour steps. Given the stack, the ordered saved words and indices, insert the words in reverse erasure order at the recorded indices. This reconstructs $W$ even for nested erasures. The sum of the lengths of the stack walk and all saved words equals $|W|$.

Here is a length-efficient way to store *each* saved closed word as bridges. Choose a minimum-$x$ vertex on the cyclic word, and a distinct maximum-$x$ vertex. If all levels coincide choose the next vertex as the second one. Use deterministic ties, for example the earliest indices in the original ordering. Take the two arcs from minimum to maximum, following the cyclic word forwards for the first arc and backwards for the second. Each is simple and lies weakly between its extreme levels. Prepending one positive $x$ step to each, with the arc translated accordingly, gives two bridges. Store their lengths and the index of the minimum in the original cyclic word. Removing the added steps and following the first arc and then the reversed second gives the cyclic word based at the chosen minimum. The index restores the original start. This works also for two opposite steps. The cost in length is exactly two per erasure.

Now fix an input walk of length $n$ as in (4). Make the two strict half-space arms of Section 2, of total length $n+1$. Process each arm as follows.

* Peel successive branches by the last-maximum rule while their lengths exceed $M$. Store them individually as bridges in their normalized orientations. There are at most $(n+1)/M$ such branches in total. If an arm is exhausted there is nothing more to store for it.
* At the first branch of length at most $M$, use it as $B$. The rest of this normalized arm, translated and reflected to be a strict half-space walk, is $T$. Its length is at most $n$ because $B$ is nonempty, and its span is smaller than the height of $B$. Apply Sections 3–4 to $T,B$ and use all successful choices in (9).
* Store the stack bridge and the two bridges per erasure in order. Record $|T|,Q,|B|$. After inversion of the erasures split $W$ at these lengths, read out $P$, put $B$ first and reflect $T$ back. Undo the alternating reflections of the peeled branches and the initial arm split.

Concatenate the stored bridges in the specified order, arm by arm. Put $D=X^{14}$. Before final padding the length is
$$
 n+1+\sum Q+2t,
$$
where $t\le440000r$ is the total number of erasures. By (6), $1+\sum Q+2t\le 1+800X^{12}+880000r\le D$ for $k\ge16$. Append an arbitrary bridge of the remaining length $g=D-1-\sum Q-2t$ so that the output has length $n+D$. By (2) the padding choices always have weight at least $\exp(-100 X^7)$, including when $g=0$.

There are at most $\exp(C_1 X^7)$ possible auxiliary records. Store the initial cut time, and per arm its number of peeled branches, their lengths, a flag for a remaining branch, the three split lengths when present, the stack length and the erasure count. For each erasure store the insertion index, the two bridge lengths and the cyclic index. Finally store $g$. The record and output bridge determine the input, the actual connector words and the padding. The displacements need no separate record since we count distinct connector words at just one chosen sequence for each pair.

For an explicit estimate, reserve zero entries for absent fixed fields. The record takes at most
$$
 16+(n+1)/M+4t\le 16+2r+1760000r\le1761000r
$$
integers. Pad the record with zeros to this last size. It is parseable from the counts and flags. Each integer has at most $n+D+2\le X^{20}$ possible values. Thus $C_1=70440000$ suffices since $\log X<k$ and $kr\le2X^7$.

For each input, sum output weights over all its choices, retaining the record. Let $\mathcal P_i$ be the successful connector family for arm $i$, using just the empty word if the arm was exhausted. For a pair of choices write $t=t(P_1,P_2)$ and $g=g(P_1,P_2)$. The sum for this input is exactly
$$
 \mu^{-n}\sum_{P_1\in\mathcal P_1,\ P_2\in\mathcal P_2}
 \mu^{-|P_1|-|P_2|}\,\mu^{-(1+2t)}\,b_g\mu^{-g}.
$$
The last two factors are bounded below uniformly by $\mu^{-(1+880000r)}$ and $\exp(-100X^7)$, respectively. The remaining sum factors over the arms. By (9) each input therefore gives at least $\mu^{-n}e^{-C_2 X^7}$ in this sum. Injectivity with records bounds the sum over all inputs by $\exp(C_1X^7)b_{n+D}\mu^{-(n+D)}$, giving the finite-scale inequality
$$
 c_n\mu^{-n}\ \le\ e^{C_3 X^7} b_{n+D}\mu^{-(n+D)}
 \qquad (0\le n\le X^{19}/k).                                  \tag{10}
$$
One may take $C_2=2000000$. Indeed $r\le X^7$, and the total negative logarithm beyond the input weight is bounded by
$$
 100000X^7+\log 4+100X^7+2(1+880000r).
$$
Thus $C_3=75000000$ works in (10). The connector length itself is paid for by its family size up to (7). Counting one selected word for every input would lose this estimate.

## 6. Returning to a given length

For large $N$ take the smallest $k\ge16$ with $N\le 2^{19k}/k$. Then
$$
 N>2^{19(k-1)}/(k-1),\qquad k=O(\log N),\qquad
 X^7=O((N\log N)^{7/19}),\qquad D=o(N).
$$
Use (10) at $n=N$ with $b_{N+D}\le\mu^{N+D}$ for the upper bound. Use it again at $n=N-D$ with $c_{N-D}\ge\mu^{N-D}$ for the bridge lower bound. This proves (1) for large lengths, and increasing $C$ covers the finitely many smaller lengths since the straight bridge always exists. No subsequence or parity restriction was used.

Explicitly, when $N>2^{300}$ we have $k\ge17$, $\log N>k-1$ and $X^5>2^{19}(k-1)$, the last inequality following already from $k-1<X$. Thus $D<N$ and $X^7<128(N\log N)^{7/19}$. Both outer inequalities in (1) hold in this range with $C=9600000000$. These constants are for reproducibility and are very loose.

For instance, the finite-length estimate of the growth constant now satisfies
$$
 0\le\log(c_n^{1/n}/\mu)\le C n^{-12/19}(\log n)^{7/19}.
$$
One consequence for the walk susceptibility $\chi(z)=\sum_{n\ge0}c_n z^n$ is
$$
 \log\chi(\mu^{-1}e^{-t})=O\big((t^{-1}\log(1/t))^{7/12}\big)
 \qquad(t\downarrow0).
$$
Indeed set $m=K t^{-19/12}(\log(1/t))^{7/12}$. For sufficiently large fixed $K$ and small $t$, $C(m\log m)^{7/19}\le tm/2$ since $\log m\le2\log(1/t)$. The correction divided by $n$ decreases for $n\ge m$. Sum at most $m+1$ terms bounded by $e^{tm/2}$ below $m$, and a geometric tail bounded by $1/(1-e^{-t/2})$ above it.

## 7. Open boundary

Put $f(n)=\log(c_n/\mu^n)$. The card asks for $f(n)=(\gamma-1)\log n+\log A+o(1)$ with a specified $\gamma$ and $0<A<\infty$. Equation (1) still permits $f(n)$ much larger than $\log n$. It gives neither an upper bound of order $\log n$, nor a nonzero lower bound of that order, nor convergence of the logarithmic slope or of its centered remainder. No numerical estimate is used to infer a limit. The argument is a partial result on the enumerative correction only.
