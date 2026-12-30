# A power improvement for counts of strict self-avoiding walks in dimensions four and three

**Partial Result for [PC-15460](https://openrsi.foundation/openrsi-physics/commons/p/PC-015460/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Let $c_n$ count nearest-neighbour self-avoiding walks of length $n$ starting at the origin in $\mathbb Z^d$, with $c_0=1$. The endpoint is free. Write $\mu=\lim c_n^{1/n}$ and $f(n)=\log(c_n\mu^{-n})$. Logarithms are natural.

**Theorem.** For $d\in\{3,4\}$ there exists $C_d<\infty$ such that for every $n\ge 2$,
$$
 0\le f(n)\le C_d(n\log n)^{a_d},\qquad
 a_d=\frac{3d-2}{2d^2+d-2}.
 \tag{1}
$$
In particular $a_4=5/17$ and $a_3=7/19$. In four dimensions this excludes growth of $f(n)$ of order $n^\theta$ on any subsequence for every $\theta>5/17$.

The previous comparison bound used here is $O(n^{2/(d+2)}\log n)$ from [On the Number of Self-Avoiding Walks. II](https://doi.org/10.1063/1.1704216), also stated in [Lectures on Self-Avoiding Walks, (1.26)](https://arxiv.org/abs/1206.2092). The improvement in the **power of $n$** is from $1/3$ to $5/17$ and from $2/5$ to $7/19$, respectively. The conjectured four-dimensional statement is much sharper,
$$
 f(n)=\tfrac14\log\log n+\log A+o(1).
$$
We do not establish even $f(n)\to\infty$. Neither the conjectured limit nor its negation follows from (1).

### Idea and relation to previous work

We use the cut at the first minimum, unfolding at alternating extrema, and the method of appending a translated bridge and erasing collisions. For comparison see [the lecture notes, §2.1](https://arxiv.org/abs/1206.2092) and [the elementary single-translation argument in §1 of the materials for issue 3676](https://github.com/hmyuuu/OP/blob/main/problems/PC-090001-4d-saw-subballistic-bound/proof.md). A straight connector giving order $D^d$ translations costs order $D$ in the logarithm of the count. We instead construct a probability law on auxiliary bridges. It has small point probabilities for the endpoint and assigns each path probability at most its critical weight times a controlled factor. This **second** requirement pays for the extra length in the count.

The construction stops a walk when its unfolded coordinate spans reach a scale $q$. The resulting family has enough critical weight to supply displacements of order $q$ at logarithmic cost $O(\sqrt q)$ per block. Concatenating many such blocks spreads the endpoint. A long auxiliary bridge could itself collide too often with the path already present. We increase the displacement scale geometrically, so that the random translation from the previous scale controls collisions along the entire next stage. All auxiliary randomness is used in a finite counting argument.

For orientation, suppressing logs in $d=4$, set $n=X^{34}$. The final translation scale is $X^{12}$, the longest appended original bridge has length at most $X^{24}$, and the last auxiliary blocks have span of order $X^4$. Order $X^8$ blocks then cost order $X^{10}$. Their combined length is at most order $X^{24}$. The collision estimate is of order $X^{34+24-48}=X^{10}$ as well. Below we keep the logarithms and prove the bounds uniformly.

## 2. Counting conventions

A path of length $j$ has weight $\mu^{-j}$, even if we temporarily allow repetitions. All paths used as separate factors are translated to start at zero. Concatenation identifies the final vertex of one factor with the initial vertex of the next. We use $C,c$ for positive constants depending at most on $d$, possibly different at each use.

Cutting a walk gives $c_{i+j}\le c_i c_j$. Dividing into blocks of any fixed length and a remainder gives $\mu=\inf_{j\ge1} c_j^{1/j}$, hence $c_j\mu^{-j}\ge1$. Also $1\le\mu\le 2d$.

Call the last coordinate $y$. A nonempty **bridge** is a self-avoiding walk satisfying $0<y_i\le y_j$ for $1\le i\le j$, where $j$ is its length. The empty bridge is allowed. A strict half-space walk satisfies just $y_i>0$ for $i>0$. A weak bridge is a self-avoiding walk allowing $0\le y_i\le y_j$ throughout. Prepending one $+y$ step makes a weak bridge a bridge. Bridges concatenate freely because all vertices after a join are strictly higher than the join. Concatenating $k$ bridges of fixed length $j$ gives distinct walks for distinct ordered lists. Taking $k$-th roots and sending $k$ to infinity proves
$$
 \sum_{\beta\ \mathrm{bridge},\ |\beta|=j}\mu^{-j}\le 1.
 \tag{2}
$$
This holds for every signed coordinate as height.

A simple closed path means a rooted ordered return with all vertices except the terminal repeat distinct, including a two-step return. Its total weight at a fixed length $j$ is at most $C(j+1)^C$. Indeed choose a coordinate with positive range and split cyclically at a minimum and maximum. The two arcs, both read from the minimum to the maximum, are weak bridges. Record their lengths, the coordinate, which arc is read forward and the position of the root on the cycle. This costs polynomially many choices and suffices to recover the ordered return. Prepending one step per arc costs $\mu^2$ in the weight bound by (2).

For any path let its excess be the number of vertex visits minus the number of distinct vertices. Erase the loop ending at the first repeated vertex, then iterate. Each erased loop is simple and each erasure decreases excess by at least one, because two visits to a vertex coalesce and at most the interior vertices of the loop disappear from the set. If the start is the unique minimum and the end is a maximum in $y$, these properties persist, and the final walk is a bridge. In particular, for $M\ge2$ and integer $k\ge0$,
$$
 \sum_{\substack{|P|\le M,\ P\ \mathrm{starts\ at\ }0\\
       0<y_i\le y_{|P|}\ (i>0),\ \mathrm{excess}(P)\le k}}
       \mu^{-|P|}\ \le\ (C M)^{C(k+1)}.
 \tag{3}
$$
To see this, record the surviving bridge, the number of loops, and in reverse erasure order each rooted loop and its insertion index. At each step there are at most $M+1$ indices and $M$ possible positive lengths. Apply the preceding polynomial bound and (2), summing over surviving lengths. Weights multiply exactly. We need no estimate on the typical number of loops.

## 3. Blocks with a specified displacement

**Lemma 1.** For every positive integer $q$ there is a nonempty finite family $\mathcal B_q$ of walks of a single length $\ell\le C q^d$ and a single endpoint $v$, such that
$$
 0\le \omega_i^{(j)}\le v_j\quad\text{for all times and coordinates},\qquad
 s:=\max_j v_j=q,\qquad
 |\mathcal B_q|\mu^{-\ell}\ge e^{-C\sqrt q}.
 \tag{4}
$$

**Proof.** We give the unfolding and the stopping rule explicitly.

For a scalar coordinate word of a path, choose the first time $p$ of its minimum. Read the left arm backwards from $p$ and the right arm forwards from $p$. On each arm cut at the last maximum, then the last minimum of the remaining word, and so on until the end. A constant arm is kept unchanged in that coordinate and has span sum zero. On a nonconstant arm the successive positive absolute changes $a_1,a_2,\ldots$ between cuts are nonincreasing. After a last extremum the remainder is strictly on one side, so $a_2\le a_1$ and $a_{i+1}<a_i$ for $i\ge2$. Denote the sum on an arm by $G$, and the sum for both arms by $F$.

Reflect the scalar increments of alternate branches so the right arm, read outwards, progresses upwards and the left arm, read outwards, downwards. Thus the scalar multipliers in outward order are $+1,-1,\ldots$ on the right and $-1,+1,\ldots$ on the left. Keep the original chronological order and all other coordinates. On each arm the successive branches now lie in successive slabs, strictly beyond each preceding boundary after its cut. The left arm except at $p$ lies strictly below the pivot level since the original minimum was first attained at $p$. The right arm lies weakly above. Each branch is isometric to the original and the separation proves self-avoidance. With the initial point at zero the new coordinate lies between zero and its final value $F$. In particular $F$ dominates the original range.

Knowing $p$ and the two lists of spans suffices for reversal. Starting at $p$ on each arm, the cut for each cumulative span is the last visit to that distance in the outward direction. Later branches lie strictly beyond it. An empty list leaves the constant arm unchanged. This works also for equal first and second spans. Unfold once in each coordinate. Since a transformation changes only the increments in that coordinate, all other scalar words are unchanged. Thus the $d$ values of $F$ give the final endpoint and the operations can be undone in reverse order.

**Overshoot.** Appending one step to the scalar word yields
$$
 F_{\rm new}\le F_{\rm old}+1.
 \tag{5}
$$
First, on an arm starting at a weak minimum, appending one step without going below that minimum increases $G$ by at most one. If the new value reaches or exceeds the preceding maximum the new sum is just the new range, at most the old range plus one. Otherwise the first cut is unchanged and the assertion follows recursively on the remaining arm with reversed sign. Constant arms satisfy it directly. This proves the assertion when $p$ stays fixed.

If the appended value is a new minimum, let $w$ be the old range. For $w=0$ the new sum is one. For $w>0$ let $j$ be the first old maximum. Reading backwards from the new minimum the first cut is at $j$, with span $w+1$. If $j<p$, the old left arm already cut at $j$ with span $w$, followed by the same remaining cuts. If $j>p$, the next cut going backwards is $p$ with span $w$, followed by the old left arm. In this latter case the old word ended at its old minimum, since a single nearest-neighbour step created a new minimum. The old right arm therefore had exactly two spans $w,w$, cutting at its last maximum and then at the old endpoint. Consequently $F_{\rm new}\le F_{\rm old}+1$ in both cases, proving (5).

**Stopping.** Stop at the first positive length at which any coordinate has $F\ge q$. Before stopping the coordinate ranges are all less than $q$, so a distinct-vertex prefix has at most $q^d$ vertices. Thus the stop occurs by length $q^d$ whenever that many steps are available. At the stop the largest $F$ is exactly $q$ by (5).

The set $\mathcal S$ of stopped walks has weight at least one. Otherwise, because the set is finite, for some $z>\mu^{-1}$ one would have $\sum_{\omega\in\mathcal S} z^{|\omega|}<1$. Start the rule afresh at each stop. Any walk is a concatenation of stopped walks and a remainder of length less than $q^d$. Dropping mutual avoidance between factors bounds $\sum c_j z^j$ by a convergent geometric series times a polynomial, contradicting $c_j\ge\mu^j$.

Finally the number of possible nonincreasing lists of positive integers with sum at most $q$ is at most $\exp(C\sqrt q)$. Indeed for $t=q^{-1/2}$ it is bounded by $e^{qt}\prod_{j\ge1}(1-e^{-tj})^{-1}$, whose log is at most
$$
 qt+\sum_{m\ge1}\frac{1}{m(e^{tm}-1)}
 \le qt+t^{-1}\sum_{m\ge1}m^{-2}.
$$
The $d$ pivots cost at most $(q^d+1)^d$ choices. Hence the unfolding multiplicity is at most $\exp(C\sqrt q)$. Its image has weight at least $\exp(-C\sqrt q)$. Pigeonhole by length and endpoint, absorbing the polynomial number of classes in this bound. This proves (4). $\square$

## 4. One random translation

**Lemma 2.** Given integers $D\ge q\ge1$, there is a random bridge $W$ such that
$$
 \begin{split}
 |W|&\le C D q^{d-1},\\
 \sup_x\Pr(W_{\rm end}=x)&\le C D^{-d},\\
 \Pr(W=w)&\le \exp\{C(D/\sqrt q+q)\}\,\mu^{-|w|}.
 \end{split}
 \tag{6}
$$
The last inequality is for each individual path. The construction allows variable lengths.

**Proof.** Use a uniform block from (4), choosing fixed coordinate permutations and sign changes as specified below. Place a single $+y$ step before each block. Whenever the transformed $y$ coordinate is nonnegative and maximal at the end, this produces a bridge, even when the block has zero vertical span. Call this a unit. The probability of a particular unit in its assigned orientation is $|\mathcal B_q|^{-1}\le e^{C\sqrt q}\mu^{-(\ell+1)}$, absorbing a factor $\mu$.

Use independent units in pairs. For each transverse axis $i<d$, permute the coordinates to put the largest span $s$ along $i$ and a remaining span $b_i$ along $y$. In the second unit negate all transverse coordinates except $i$ relative to the first, so the pair has displacement
$$
 2s e_i+2(b_i+1)e_y.
$$
For a vertical pair put $s$ along $y$ and negate all transverse coordinates in the second unit. Its displacement is $2(s+1)e_y$. Both units use fresh independent blocks from the same endpoint class. The second orientation reflects the unwanted transverse components of that endpoint. All permutations, including choices at ties, are fixed beforehand.

Choose independent uniform counts $k_i\in\{0,\ldots,\lfloor D/q\rfloor-1\}$ for every type, including the vertical one. Concatenate in a fixed order. Independently choose uniform residues $r_i\in\{0,\ldots,2s-1\}$ for $i<d$ and $r_y\in\{0,\ldots,2(s+1)-1\}$. Finish with a bridge taking one upward step, then $r_i$ positive steps in each transverse coordinate in order, then $r_y$ upward steps. The endpoint is
$$
 x_i=2s k_i+r_i\quad(i<d),\qquad
 y=1+\sum_{i<d}2(b_i+1)k_i+2(s+1)k_y+r_y.
 \tag{7}
$$
It determines the counts and residues by division, first transversely, then vertically. There are at least $cD^d$ equiprobable endpoints because $\lfloor D/q\rfloor\ge D/(2q)$ and $s=q$.

There are at most $2dD/q$ units, each of length $O(q^d)$, and the final deterministic path has length $O(q)$. This proves the length bound. Given the path, (7) fixes the counts, so all unit boundaries and orientations are known. Multiplying their probability bounds and paying $\mu^{O(q)}$ for the last path proves (6), even if the probabilities for the counts and residues are bounded simply by one. $\square$

## 5. Choosing the scales

For sufficiently large integer $n$ put
$$
 \begin{gathered}
 m=2d^2+d-2,\quad p=3d-2,\quad X=(n\log n)^{1/m},
 \quad K=X^p,\quad R=K/\log n,\\
 H=X^{4(d-1)},\qquad Q=X^{2(d-2)},\qquad B=X^{2d(d-1)}.
 \end{gathered}
 \tag{8}
$$
$K$ is the allowed logarithmic cost. $R$ controls the number of objects each requiring $O(\log n)$ bits of extra information. $H$ is a displacement scale, $Q$ a block span scale and $B$ a length threshold. We use the identities
$$
 B=n/R=H Q^{d-1}=H^{d/2},\qquad
 H/\sqrt Q=K,\qquad n B/H^d=R .
 \tag{9}
$$
In $d=4$ one has $(m,p)=(34,10)$ and in $d=3$ one has $(m,p)=(19,7)$.

Let $D_0=\lceil R\rceil$, $D_j=2^jD_0$, stopping at the first $J$ with $D_J\ge H$. Then $H\le D_J<2H$ and $J=O(\log n)$. For $0\le j\le J$ set
$$
 q_j=\left\lceil Q(D_j/H)^{3/2}\right\rceil .
 \tag{10}
$$
The unrounded quantity is at least $X^{(d-2)/2}/(\log n)^{3/2}$ by (8), which tends to infinity. Its ratio to $D_j$ is at most $\sqrt2 Q/H=o(1)$. Thus for all sufficiently large $n$ we have $1\le q_j\le D_j$ and rounding increases it by at most a factor two.

First choose an initial random bridge $U$ independently of everything else. Take one upward step, then independent uniform numbers in $\{0,\ldots,D_0-1\}$ of positive steps along each of the $d$ axes in order, ending with the vertical axis. This gives exactly $D_0^d$ equiprobable endpoints, $|U|\le dD_0$, and $\Pr(U=u)\le e^{C R}\mu^{-|u|}$. Its short length will control the first collisions without any prior random translation.

Independently sample the bridges $W_j$ of (6) with parameters $(D_j,q_j)$. Concatenate $U$ followed by these bridges in increasing order to form $W$. The stages are treated as separate random choices. With $u_j=D_j/H$, (6), (9) and (10) give
$$
 \begin{split}
 |W_j|&\le C B u_j^{1+3(d-1)/2},\\
 \sum_{j=0}^J |W_j|&\le C B,\\
 \sum_{j=0}^J (D_j/\sqrt{q_j}+q_j)
 &\le C\sum_{j=0}^J(K u_j^{1/4}+Q u_j^{3/2})\le C K .
 \end{split}
 \tag{11}
$$
Here $D_j q_j^{d-1}\le C H Q^{d-1}u_j^{1+3(d-1)/2}$ and $D_j/\sqrt{q_j}\le (H/\sqrt Q)u_j^{1/4}$. For each $\eta>0$ we have $\sum_j u_j^\eta\le 2^\eta/(1-2^{-\eta})$ and $Q\le K$. In particular every specified ordered tuple including $U$ has probability at most $e^{CK}\mu^{-|W|}$. For $j\ge1$ the sum of the previous displacements has point probabilities at most $C D_j^{-d}$. Condition on all earlier stages except $W_{j-1}$ and use (6) with $D_{j-1}=D_j/2$. For $j=0$ the previous displacement comes from $U$ alone and obeys the same bound. The final displacement has point probabilities at most $C H^{-d}$ by the same argument using $W_J$.

## 6. Appending a bridge at controlled cost

Fix a strict half-space walk $\xi$ of length at most $n$ and a bridge $\beta$ of positive length at most $B$ whose height is at least the maximum height of $\xi$. Here $\xi$ can be empty. Consider the path
$$
 P=\xi\ \Vert\ U\ \Vert\ W_0\ \Vert\cdots\Vert\ W_J\ \Vert\ \beta ,
 \tag{12}
$$
where $\Vert$ means concatenation of increments. The initial vertex is a unique minimum. The terminal height is $y_{\rm end}(\xi)+y_{\rm end}(W)+y_{\rm end}(\beta)\ge\max_i y_i(\xi)$ and is maximal on the appended bridge. Hence it is a global maximum. The entire portion after $\xi$ is a bridge, so any repetition comes from a coincidence with $\xi$. At every join count the common visit just once.

For $U$ the number of coincidences is at most its length,
$$
 |U|\le dD_0=O(R).
 \tag{13}
$$
For $j\ge0$ condition on the path $W_j$ alone. Each pair consisting of a vertex of $\xi$ and a noninitial vertex of $W_j$ can coincide only at a prescribed value of the previous displacement. Explicitly, for local stage vertices $w_b$ and previous displacement $S_j$, the required value is $S_j=\xi_a-\xi_{\rm end}-w_b$. The previous stages are independent of $W_j$. Summing the point probability bound from §5 over $a$ and $b>0$ gives a conditional expected count at most
$$
 C(n+1)|W_j|D_j^{-d}
 \le C R\,u_j^{(d-1)/2}.
 \tag{14}
$$
The exponent here is $1+3(d-1)/2-d=(d-1)/2>0$, and the prefactor follows from $nB/H^d=R$. Thus the sum over the geometric scales is $O(R)$. For $\beta$ the expected count is at most $C(n+1)B H^{-d}=O(R)$. No independence among individual coincidences is needed. The expected excess is at most $CR$. Bounding the probability of a positive threshold exceedance by the expectation divided by that threshold, for $C_0\ge 2C$ the event
$$
 \mathrm{excess}(P)\le C_0R
 \tag{15}
$$
has probability at least $1/2$ for **every** admissible input pair.

**Lemma 3.** The sum of $\mu^{-|\xi|-|\beta|}$ over all such ordered input pairs is at most $e^{CK}$.

**Proof.** For each pair retain the good tuples of stages in (15), multiplying the pair weight by each tuple's probability. The resulting sum is at least half the claimed input sum. For an ordered tuple $\tau=(U,W_0,\ldots,W_J)$ write $p(\tau)$ for its probability. By (11) each retained term satisfies
$$
 \mu^{-|\xi|-|\beta|}p(\tau)
 \le e^{CK}\mu^{-|\xi|-|\beta|-|W|}=e^{CK}\mu^{-|P|}.
$$
This comparison uses the probability of the entire path tuple. An estimate for its endpoint alone would not pay for the added steps. Given $P$ and the lengths of $\xi,\beta,U$ and the individual stages, all factors are recovered by slicing the increments. In particular no choices of past translations have to be guessed. By (11) and $B=n/R$ the length is at most $Cn$. There are at most $(Cn+1)^{J+4}=\exp(O((\log n)^2))$ length lists. Use (3) with $M=\lceil Cn\rceil$ and $k=\lceil C_0R\rceil$. The total is bounded by
$$
 \exp\{C K+C(\log n)^2+C(R+1)\log n\}\le e^{C'K}.
$$
This proves the lemma. $\square$

## 7. From pairs to the prescribed coefficient

Fix an upper length $n$ and the parameters (8). Start with any nonempty strict half-space walk of length at most $n$. Its prefix through the last maximum is a bridge. The rest, translated to start at zero and reflected in the height coordinate, is a strict half-space walk of maximum height at most that of the prefix. Indeed the original heights after the last maximum are strictly below it and strictly positive. Whenever the prefix length exceeds $B$, peel it off and repeat on this reflected remainder. The number of peeled bridges is at most $n/B=R$.

Stop with either the empty path or a nonempty prefix bridge $\beta$ of length at most $B$ and its reflected remainder $\xi$. This is exactly the pair in Lemma 3, in reversed order from (12). The list of peeled bridges and this terminal data recover the initial walk, since each reflection is its own inverse. All weights multiply. For each peeled bridge the total weight summed over lengths at most $n$ is at most $n$ by (2). Dropping constraints between factors, the total strict half-space weight through length $n$ is at most
$$
 (1+e^{CK})\sum_{j=0}^{\lfloor R\rfloor} n^j\le e^{C'K}.
$$

Finally split an arbitrary walk of length $n$ at its first minimum in $y$. The reversed prefix is a strict half-space walk, and one upward step prepended to the forward suffix makes another. Their lengths sum to $n+1$, their ordered pair determines the original walk and the extra step costs a factor $\mu$. Apply the preceding bound with upper length $n+1$ to each factor. This proves (1) after enlarging the constant for the finitely many small lengths. $\square$

## 8. Consequences and boundary

At $d=4$ the coefficient estimate gives the following one-sided susceptibility control. For $0<t<1/2$ and $\chi(z)=\sum_{n\ge0}c_n z^n$,
$$
 \frac{1}{1-e^{-t}}\le \chi(e^{-t}/\mu)
 \le \exp\!\left[C\left(\frac{\log(1/t)}{t}\right)^{5/12}\right].
 \tag{16}
$$
Indeed put $a=5/17$ and $N=\lceil L t^{-1/(1-a)}(\log(1/t))^{a/(1-a)}\rceil$ with $L$ sufficiently large. For small $t$ the right side of (1) at $N$ is at most $tN/2$ since $\log N=O(\log(1/t))$ and $L^{a-1}$ can be made small. The ratio $(n\log n)^a/n$ decreases for large $n$, so the tail from $N$ is bounded by a geometric series of ratio $e^{-t/2}$. The head is bounded by $N e^{tN/2}$ after adjusting for $n=0,1$. This proves the upper bound near zero since $a/(1-a)=5/12$. Increase $C$ on the remaining interval by monotonicity of the series. The lower bound uses $f(n)\ge0$.

For two independent uniform strict $n$-step walks the probability that their only common vertex is the origin is $c_{2n}/c_n^2$ by reversing the first and translating the concatenation. Thus it is at least $\exp[-C(n\log n)^{5/17}]$ in four dimensions. The conjecture would instead give an equivalent $A^{-1}(\log n)^{-1/4}$.

All estimates concern strict walks on the infinite lattice. No weak-repulsion asymptotic, finite-volume scaling law, or Tauberian converse is used. In particular (16) is far too weak to identify the susceptibility logarithm. The open part is to prove or refute convergence of $f(n)-\frac14\log\log n$ to a finite real number.

## 9. Verification scope

The argument is self-contained. The cited works give context and the prior bounds used for comparison. The companion program checks finite instances of the maps, their inverses, probability counts and the exponent identities. These checks can detect mistakes in the constructions. The proof of the estimates at arbitrary length is the mathematical argument above and requires expert review.
