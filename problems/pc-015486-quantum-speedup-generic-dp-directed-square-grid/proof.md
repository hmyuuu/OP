# A sharp limit for parallel walks in quantum lower bounds for the directed grid

**PC-15486 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

Write $L(s)=\log_2(2s)$ for $s\ge1$. In the directed grid on
$\{0,\ldots,n\}^2$, the ordinary steps increase one coordinate by one.
An optional diagonal step increases both by one. The input oracle XORs the
presence bit or the binary cost of a named edge into an answer register.
Queries may be coherent. Costs are nonnegative integers and the cost
register is large enough for the specified alphabet. All lower bounds
are for worst-case queries, with success probability at least $2/3$ on
each input. We charge nothing for computation between queries.

**Theorem 1 (grid).** The following bounds hold with or without the
diagonal steps.

* Deciding whether the origin reaches $(n,n)$ on present edges takes
  $\Omega(n^{3/2}/L(n)^{3/4})$ queries. This also holds for deciding
  whether the optimum cost is zero with costs in $\{0,1\}$.
* Outputting the reachability bits from the origin at all $n+1$ vertices
  of $i+j=n$, with joint success probability at least $2/3$, takes
  $\Omega(n^2/L(n)^{3/2})$ queries.
* For costs in $\{0,\ldots,M\}$, $M\ge1$, outputting the exact optimum
  takes

  $$
  \Omega\!\left(n^{3/2}\min\left\{1,\sqrt{M/L(n)^{3/2}}\right\}\right).
  $$

  In particular $O(\log^{3/2} n)$ maximum cost suffices to force
  $\Omega(n^{3/2})$ queries. For $M\ge2$ the construction only needs
  to distinguish two consecutive optimum values.

**Theorem 2 (limit of the reduction method).** Consider a binary word $x$
of length $m\ge1$. At each time $1\le t\le m$ test whether the number $P_x(t)$ of ones
in its first $t$ bits belongs to a fixed nonempty finite set
$I_t\subset\mathbb Z$. Accept if every test passes. Put
$w_t=1+\max I_t-\min I_t$ and $A=\sum_t w_t$. Call this a walk test.
Its nonnegative adversary bound satisfies
$$
  \operatorname{Adv}_+(f)\ \le
  C\min\left\{m,\sqrt{mA/L(m)^{3/2}}\right\}.                 \tag{1}
$$
Here and below constants are absolute unless a parameter is indicated.
Take an OR of such tests of lengths $m_j\le 2n$ and total
$\sum_j A_j\le C_0 n^2$. Its nonnegative adversary bound is at most
$O_{C_0}(n^{3/2}/L(n)^{3/4})$. This holds with arbitrary promises,
fixed bits and shared or complemented input literals. The order is
attained by walks realized inside the grid in Theorem 1 for a fixed
area constant $C_0$.

The charge $w_t$ counts the integer positions from the lowest to the
highest allowed count, including any holes. A walk with steps $+1$ and $-1$ has
height $2P_x(t)-t$ after $t$ steps, so this charge counts a parity-adjusted interval of
heights. The assumptions model disjoint strips of varying widths with
one direction bit per time, including a prescribed final height. The
bound concerns adversaries on the **source bits**. It puts no restriction
on signed adversaries. Other encodings of walks and general grid
instances with branching lie outside the conclusion. The upper bound
on the method does not provide a quantum algorithm.

Section 8 also gives a matching $\Theta(n\sqrt p)$ quantum bound
and $\Theta(np)$ randomized classical bound when there are at most
$p$ entrances to a nonbranching middle region, for
$p\le c_0 n/L(n)^{3/2}$.

**Context.** [Quantum Lower and Upper Bounds for 2D-Grid and Dyck
Language](https://arxiv.org/pdf/2007.03402#page=10), §5.1, Theorem 7
and Corollary 1, uses parallel bounded-height walks and proves
$\Omega_\epsilon(n^{3/2-\epsilon})$ for each fixed $\epsilon>0$.
The ratio of the first lower-bound function in Theorem 1 to
$n^{3/2-\epsilon}$ is $n^\epsilon/L(n)^{3/4}$, which tends to infinity. The power $3/2$ has not increased.
The new step is to distribute amplitude across many ways of splitting
a total count between two halves. Changing the count by one shifts
a smooth amplitude profile by at most one position. The resulting
loss per level is quadratic in the reciprocal profile width, so
a width proportional to $\sqrt{\log n}$ keeps a constant fraction
of the incidence form over $\Theta(\log n)$ levels.
For the converse we adapt a four-child tree probe from the literature on
continual counting. When two words have few differences but distinct
totals, a path down the tree detects one change. The exceptional leaves
that can signal the change occupy a small fraction of the word. This
yields a distribution for each input that limits the adversary ratio.

There is a related subtlety in [The Quantum Strong Exponential-Time
Hypothesis](https://arxiv.org/pdf/1911.05686v2#page=17), §4.4. Theorem 6
there states $\Omega(m^{1-o(1)})$ for restricted Dyck at height
$\omega(\log m)$. Nearby prose suggests linearity. The counting estimate
in [Appendix C, items 5 and 7](https://arxiv.org/pdf/1911.05686v2#page=34)
has a factor $2^{-(t+2)}$ with $t+2=\log_k(N/2)$.
In fact it tends to zero whenever $\log k=o(\log N)$, even if
$k$ grows without bound. Thus that estimate alone does
not justify dropping the loss for arbitrary growing $k$. We use neither
a linearity assumption nor a complexity hypothesis. Sections 3 and 7
give a linear lower bound at a specific height and a matching threshold
for the nonnegative adversary method.

## 2. Adversary facts with proofs

For a partial Boolean function take a rectangular nonnegative matrix $G$
with rows labeled by yes inputs and columns by no inputs. Write
$\Delta_i[x,y]=[x_i\ne y_i]$, use entrywise product $\circ$, and let
$\|\cdot\|$ denote Euclidean operator norm. Define $\operatorname{Adv}_+$
as the supremum of $\|G\|/\max_i\|G\circ\Delta_i\|$ over nonzero such
matrices, with value zero for a constant function. Transposing exchanges
the classes. This is the rectangular form of the usual spectral method,
as can be seen by using $G,G^{\mathsf{T}}$ as the two off-diagonal blocks.
For background see [Negative weights make adversaries stronger](https://arxiv.org/pdf/quant-ph/0611054v2#page=3),
Theorem 2 and §§2–3. The following arguments need only nonnegative weights.

**Lower bound.** A $T$-query algorithm with error $\epsilon<1/2$ satisfies
$$
  2T\max_i\|G\circ\Delta_i\|\ \ge
  (1-2\sqrt{\epsilon(1-\epsilon)})\|G\|.                   \tag{2}
$$
Choose unit left and right vectors $u,v$ attaining the norm, taken
nonnegative by replacing entries by absolute values. Purify the algorithm
by retaining random choices and measurement records in additional
registers and controlling subsequent operations on those records. Pad
early stops with idle queries using a fixed dummy index. Track the sum
of overlaps of states on $x,y$ with coefficients $u_x G[x,y]v_y$.
Initially it is $\|G\|$. Input-independent unitaries preserve it. At the
end, projection onto the two output subspaces and Cauchy–Schwarz bound
each absolute overlap by $\sqrt{pq}+\sqrt{(1-p)(1-q)}$ for yes-output
probabilities $p\ge1-\epsilon$, $q\le\epsilon$. This is at most
$2\sqrt{\epsilon(1-\epsilon)}$ by writing the square roots as cosines
and sines of angles in $[0,\pi/2]$.

Before a query let $a_{xi},b_{yi}$ be the norms of the components at
index $i$. The change there vanishes for equal symbols and is at most
$2a_{xi}b_{yi}$ in absolute value otherwise. Summing gives a change
bounded by
$2\sum_i\|G\circ\Delta_i\|\|(u_x a_{xi})_x\|\|(v_y b_{yi})_y\|$.
The sums of the squared vector norms on each side are one. Another
Cauchy–Schwarz proves (2).

**Upper certificate.** Suppose every input $x$ has a probability
distribution $p_x$ on positions and all opposite pairs obey
$$
 \sum_{i:x_i\ne y_i}\sqrt{p_x(i)p_y(i)}\ \ge\ 1/D.       \tag{3}
$$
Then $\operatorname{Adv}_+\le D$. Multiply (3) by $u_xG[x,y]v_y$ and
sum. Each term grouped by $i$ is bounded with $G\circ\Delta_i$ as above,
using $\sqrt{p_x(i)},\sqrt{p_y(i)}$ instead of the component norms.
This gives $\|G\|/D\le\max_i\|G\circ\Delta_i\|$. Uniform distributions
give $D=m$. Distributions may depend on the whole input.

**Combining independent copies.** For binary inputs, suppose the two
classes have unit vectors $u,v$ and a zero-one matrix $G$ joining only Hamming neighbors,
with $u^{\mathsf{T}} Gv\ge g$. For any specified bit there is at most
one neighbor of each word obtained by flipping that bit. Hence each
filtered matrix is a partial matching
and has norm at most one. For OR on $p$ independent copies, restrict the
no side to all no and the yes side to exactly one yes. In row block $j$
use $G$ at position $j$ and identity on the other copies. This still joins
only Hamming neighbors. Test against $v^{\otimes p}$ and the stack of
$p$ unit vectors with $u$ at $j$ and $v$ elsewhere, divided by $\sqrt p$.
The resulting bound is $\sqrt p\,g$.

For parity of the $p$ answers, use the symmetric off-diagonal matrix
with blocks $G,G^{\mathsf{T}}$ and sum its actions on the individual factors
with identity elsewhere. All entries join opposite parities and are zero
or one. The unit vector with blocks $(u,v)/\sqrt2$, tensored $p$ times,
has quadratic form at least $pg$. The norm of the symmetric matrix equals
that of its even-to-odd block by squaring. This yields $pg$ for parity.
All the arguments also apply to subfamilies of the two classes by
extending matrices and vectors by zeros.

## 3. A walk with linear query complexity

Let $B\ge1$ and $d\ge0$ be integers. Write
$$
 m_d=8B\,2^d,\qquad H_d=8B+4Bd,\qquad S_x(t)=2P_x(t)-t .
$$
For each integer $|q|\le2B$ we construct a nonnegative unit vector
$u_{d,q}$ supported on words of length $m_d$ with
$$
 S_x(m_d)=2q,\qquad |S_x(t)|\le H_d\quad(0\le t\le m_d).
$$
At depth zero take the uniform unit vector on words of weight $4B+q$.
Here weight means number of ones, so the base height bound follows
from the length alone.
Writing $v_+=\max(v,0)$, use the normalized tent
$$
 c_j=(B+1-|j|)_+/\sqrt Z,\qquad
 Z=\sum_{j\in\mathbb Z}(B+1-|j|)_+^2
  =(B+1)(2(B+1)^2+1)/3 .
$$
For $d\ge1$ put $l=\lfloor q/2\rfloor$ and $r=\lceil q/2\rceil$. Define
$$
 u_{d,q}=\sum_{j=-B}^B c_j\,u_{d-1,l+j}\otimes u_{d-1,r-j}.       \tag{4}
$$
The child labels lie in $[-2B,2B]$. The summands before weighting are
orthonormal because their left weights differ. The endpoint follows by
addition. In the second half the starting height has absolute value at
most $4B$, which proves the height assertion by induction.

Let $G_{d,q}$ join all words of weight $m_d/2+q$ to words obtained by
changing just one zero to one. Put
$g_{d,q}=u_{d,q}^{\mathsf{T}}G_{d,q}u_{d,q+1}$ for $-2B\le q<2B$.
At the leaves, counting edges from both sides gives
$$
 g_{0,q}=\sqrt{(4B-q)(4B+q+1)}\ge 2B .
$$
For the induction, let $\gamma_d=\min_{-2B\le q<2B}g_{d,q}$.
Compare the split of $q$ with the split of $q+1$. One of $l,r$ increases
by one. A changed bit in that half pairs equal $j$ labels, and a changed
bit in the other half pairs labels differing by one to keep the untouched
half identical. In each case the unchanged unit vectors have inner
product one. In the equal-label case the coefficient sum is $\sum_j c_j^2=1$.
In the shifted case it is
$$
 \rho=\sum_j c_j c_{j+1}
   =1-\tfrac12\sum_j(c_j-c_{j+1})^2
   =1-\frac{3}{2(B+1)^2+1}.
$$
Indeed the unnormalized tent has $2(B+1)$ unit differences. Each
paired term contains a child incidence form at least $\gamma_{d-1}$.
Thus $\gamma_d\ge(1+\rho)\gamma_{d-1}$ and
$$
 g_{d,q}\ge 2B(1+\rho)^d
 =\frac{m_d}{4}(1-\eta)^d,\qquad
 \eta=\frac{3}{4(B+1)^2+2}.                                  \tag{5}
$$
This computation keeps the normalization at every level. If $B^2\ge d$,
Bernoulli's inequality gives $(1-\eta)^d\ge1-d\eta\ge1/4$, and
$g_{d,0}\ge m_d/16$. More generally,
$(1-\eta)^d\ge\exp(-2d\eta)$ since $\eta\le1/2$.

The walk test requiring $|S_x(t)|\le H_d$ and $S_x(m_d)=0$ accepts the
$q=0$ support and rejects the $q=1$ support. We may restrict the
adversary to these supports. The only distinction needed is two units
of final height. Equation (5), together with (2) and the partial
matching property, gives linear query complexity at height
$O(L(m_d)^{3/2})$ when $B$ is of order $\sqrt{d+1}$.

## 4. Embedding and reading the frontier

For sufficiently large $n$, choose
$B=\lceil\sqrt{L(n)}\rceil$ and the largest $d\ge0$ with
$m=m_d\le n/2$. Then $n/4<m\le n/2$, $d\le B^2$, and
$H=H_d=\Theta(L(n)^{3/2})$ since $d=\log_2(m/(8B))=\Theta(L(n))$.
Use coordinates $t=i+j$, $z=i-j$.
At time $t$ the admissible values have $z\equiv t\bmod 2$ and
$|z|\le\min(t,2n-t)$. Each ordinary edge increases $t$ by one
and changes $z$ by $+1$ or $-1$.

Let $s=n-m$. Choose centers $c$ from $s\bmod 2$ upwards in steps of
$2H+2$, ending at the last center $\le s-H$. For large $n$ this gives
$p=\Theta(n/H)$ centers. The intervals $[c-H,c+H]$ are disjoint and
fit within $[-s,s]$. At both times $s,n$ each center is a valid vertex
since $m$ is even. Associate an independent word $x^c$ to each center.
For ordinary edges use the following rules, with $t$ the tail time.

| Tail time | Present edges |
| --- | --- |
| $t<s-1$ | All |
| $t=s-1$ | Those whose head has a center value of $z$ |
| $s\le t<n$ | Those with both $z$ values in the same interval and increment $2x^c_{t-s+1}-1$ |
| $t=n$ | Those whose tail has a center value of $z$ |
| $t>n$ | All |

Disable all diagonal edges. Every initial port is reachable. From that
port the only possible trajectory in the middle has offset
$S_{x^c}(t-s)$ from $c$, and it stops if the next step leaves the
interval. The only exits to the suffix are the terminal ports, each
of which can reach the sink. The disjoint intervals preclude switching.
Consequently the sink computes the OR of the tests and the center bits
at time $n$ give all their answers separately.

Each edge is fixed or reads one literal. It can be simulated coherently
with at most two bit queries by computing the index, querying into a
temporary register, writing the answer, then uncomputing. The OR bound
of §2 gives $\Omega(m\sqrt p)$ and parity of the center bits gives
$\Omega(mp)$ for the full frontier. Assigning cost zero to present
edges and one to every other edge, including optional diagonals, makes
zero optimum equivalent to connectivity. These are the first two
claims of Theorem 1.

For a frontier algorithm that only guarantees a separate success
probability for each bit, the same query lower bound follows by the
overlap proof of (2) on the parity matrix. Each pair in its support
differs in one answer, so projecting onto that particular bit for that
pair bounds the final overlap just as before. This statement assumes
the bits are outputs of the same run.

## 5. Trading maximum cost for row spacing

Use $m,H$ as in §4. For $M\ge2$ put $W=M-1$ and
$b=\lceil H/W\rceil$. Place a word from §3 on every horizontal track
$j=0,b,2b,\ldots,\lfloor n/b\rfloor b$. In columns $i=0,\ldots,m-1$
the cost of the horizontal step equals bit $i+1$ on a track and is
one on all other rows. Later horizontal steps are free. Vertical steps
cost $W$ when $0<i<m$ and zero elsewhere. Give optional diagonal
steps cost $M$. Each can be replaced by an ordinary two-step path
costing at most $1+W$, so the optimum is unchanged by omitting them.

The optimum equals the least track total. The upper bound follows by
choosing the track at column zero and leaving at column $m$. For the
reverse bound, we will replace all off-track horizontal steps in
the first $m$ columns by track steps and account for each change
of track using paid vertical steps.

If any of the first $m$ horizontal steps are on tracks, retain all
those track indices in order. Assign every intervening off-track step to the
most recent retained index, and any initial off-track steps to the
first retained index. If there is no retained step assign everything
to track zero. Let $a$ be the number of strict changes in this sequence.
The replacement cannot raise horizontal costs because every off-track
step in these columns costs one. Each strict change corresponds to
consecutive retained steps on distinct tracks. Between these steps
the original path makes at least $b$ vertical moves at columns strictly
between $0$ and $m$. The corresponding portions of the path have no
vertical edges in common. Thus the vertical cost is at least $abW$.

For a track $j$ let $C_j(t)$ be its first $t$ bits summed. All satisfy
$|C_j(t)-t/2|\le H/2$. If the new sequence uses tracks
$j_0,\ldots,j_a$ in order with changes after steps $t_1,\ldots,t_a$,
its horizontal total through column $m$ is
$$
 C_{j_a}(m)+\sum_{k=1}^a
    (C_{j_{k-1}}(t_k)-C_{j_k}(t_k))\ \ge\ C_{j_a}(m)-aH.
$$
Since $bW\ge H$, adding the vertical cost proves the claim. Hence
the two OR classes give optima $m/2$ and $m/2+1$. There are
$\Theta(n\min\{1,M/H\})$ tracks. The simulation again costs at
most two queries per edge. Equation (5) and §2 prove the last claim
of Theorem 1, with $M=1$ supplied by §4.

For perspective, any fixed threshold predicate on the grid optimum
has $\operatorname{Adv}_+=O(n^{3/2})$ regardless of alphabet. In (3)
a yes input for optimum at most the threshold can use uniform weights
along a qualifying path of length at most $2n$. A no input uses uniform
weights on all $O(n^2)$ edges. At least one path cost entry differs.
For the threshold $m/2$ the construction with $M\ge H+1$
attains this order even on the cost
coordinates themselves, since each variable horizontal edge is a
distinct input bit and all other entries are fixed.

## 6. Proof of the method limit

### 6.1 A deterministic list of exceptional positions

We need to locate a changed bit given two walks, but the distribution
assigned to either input in (3) can depend only on that input. The
following lemma gives a short list for each input.

Use a complete ordered four-child tree of depth $k\ge1$ whose leaves
are the $4^k$ positions of a real vector $z$ of range at most $R$
(maximum minus minimum). Each node is an interval. At an internal node
$v$ let $M_i$ be the maximum on child $i$ in left-to-right order
$1,2,3,4$. Set
$$
 D_v=M_3-M_1,\qquad a=1+512R/k,\qquad
 F(d)=\max(-a,\min(a,d)).
$$
Give its four outgoing edges the scores $(0,F(D_v),0,-F(D_v))$.
For a leaf $i$ define $T_z(i)$ as the sum along its path. Put $i$ on
the list $E(z)$ if at least one of these conditions holds.

1. The path takes child 2 fewer than $k/8$ times.
2. At least $k/32$ visited internal nodes satisfy $|D_v|>a-1$.
3. $|T_z(i)|\ge k/64$.

We use the same upper bound $R$ when comparing two vectors. This
probe adapts the clipped four-child scores and maximum potential in
[Tight Lower Bounds for Differentially Private Continual Counting](https://arxiv.org/pdf/2609.17650v3#page=7),
§§3.1–3.3. Here one pair of probe children suffices. We give the full
counting argument and a separate argument for multiple changes.

**Lemma 3.** For some absolute $c>0$,
$$
 |E(z)|/4^k\le 4\exp(-c k/a^2).                              \tag{6}
$$
Suppose $z,z'$ each have range at most $R$, and
$$
 z'_i-z_i=u+\sum_{j\le i} e_j
$$
for some real constant $u$ and integers $e_j$ with at most $r$ nonzero
entries and nonzero total. If $(1+2a)r\le k/32$, some changed index
($e_i\ne0$) lies in $E(z)\cup E(z')$.

*Proof.* A uniform leaf picks uniform children conditionally at every
node. For a sum of $k$ conditionally mean-zero variables bounded in
absolute value by $b>0$, either one-sided tail at distance $t>0$ is at
most $\exp(-t^2/(2kb^2))$. Indeed convexity bounds the conditional
exponential moment by $\cosh(\lambda b)\le\exp(\lambda^2 b^2/2)$,
the latter inequality following termwise from the series. Iterate
and use Markov's inequality with $\lambda=t/(kb^2)$, negating the
variables for the lower tail. Centered child-2 indicators with $b=1$
control condition 1. The scores have conditional mean zero and
$b=a$, giving the two tails for condition 3.

At any node counted in condition 2, the child having the smaller of
$M_1,M_3$ has maximum more than $a-1$ below the parent maximum.
Count a hit when such a node is visited and that designated child is
taken. Conditional expected hits at this step equal a quarter of the
indicator of such a node. If $R>0$ the number of hits is at most
$R/(a-1)=k/512$, since the maxima decrease along the path. If $R=0$
condition 2 is impossible. Thus condition 2 entails a downward
deviation at least $k/128-k/512=3k/512$ in the sum of the centered
hit indicators. Apply the same tail bound with $b=1$. These estimates
give (6), for example with $c=1/131072$.

For the second assertion interchange the vectors if necessary so the
total is positive. Descend at each node into a child whose sum of
$e_j$ is positive. The leaf reached has $e_i>0$. At most $r-1$ path
nodes have a changed position in an off-path child, because their
off-path sets are disjoint and omit the final leaf. Call those nodes
bad. A bad node can reduce $T_{z'}(i)-T_z(i)$ by at most $2a$.

At every other node all changes in it are in the path child. Prior
changes outside the node give only a common additive shift. On taking
child 2, $D_v$ increases by the positive integer sum in the node, so
its clipped value increases by at least one if $|D_v(z)|\le a-1$,
and never decreases. On taking child 4 the difference of the two
probes is unchanged. The other two choices have zero score. If the
leaf is outside both lists the score increase is therefore at least
$$
 k/8-k/32-r-2ar\ \ge\ k/16.
$$
But two scores of absolute value below $k/64$ cannot be that far
apart. This proves the lemma. $\square$

### 6.2 Passing from one block to arbitrary walk tests

For large $m$ take $k=\lfloor(\log_4 m)/2\rfloor$,
$h=4^k\le\sqrt m$, and set
$$
 \beta=\sqrt{A/(m k^{3/2})}.
$$
It suffices to give (3) with $D=O(m\beta)$, since
$k=\Theta(L(m))$ and uniform weights always give $m$. We may assume
$\beta<1$ and have $\beta\ge k^{-3/4}$ since $A\ge m$.
Finitely many small lengths are covered by increasing the absolute
constant.

Declare times with $w_t>\beta k^{3/2}$ wide. Their set $U$ has
size at most $m\beta$. Partition the remaining times in their original
order into consecutive blocks of $h$ retained times and a possible
short last block. For a word $x$ use the residuals
$z_x(t)=P_x(t)-\min I_t$ on retained times. Put
$$
 r=\lceil1/\beta\rceil,\qquad R=\beta k^{3/2}+2r .
$$
For each full block of range at most $R$ take its list from Lemma 3,
with parameter $R$, and let $E_x$ be their union on original indices.
Skip blocks of larger range. The parameters satisfy, uniformly as
$k$ grows,
$$
 a=1+512R/k=O(1+\beta\sqrt k),\qquad
 (1+2a)r=O(k^{3/4}+\sqrt k)=o(k).
$$
Indeed $r\le2k^{3/4}$ and $\beta r\le2$. Explicitly,
$(1+2a)r\le 6k^{3/4}+10240\sqrt k\le k/32$ for $k\ge 2^{40}$.
This deliberately loose sufficient cutoff is only for the asymptotic
upper bound. Below it one can use $D=m$ with a larger constant in (1).
Also
$k/a^2=\Omega(\min\{k,\beta^{-2}\})$, so (6) implies
$|E_x|\le C_1 m\beta^2$. To see the last step, the exponential is
at most the sum of $\exp(-c'k)$ and $\exp(-c'/\beta^2)$ for some
$c'>0$. The first is $O(k^{-3/2})=O(\beta^2)$ and the second is $O(\beta^2)$.

For a rejecting word $y$, fix its first failed time $t_y$. In the
retained prefix through $t_y$, let $J_y$ be the terminal remainder
after taking all full blocks, of size less than $h$. For accepting
words set $J_x=\varnothing$. Give every input $x$ the equal mixture
of uniform distributions on the following four sets, replacing an
empty set by all positions,
$$
 [m],\qquad U,\qquad E_x,\qquad J_x .
$$

Consider an accepting $x$ and rejecting $y$.

* A difference in $U$ contributes at least $1/(4m\beta)$, since both
  words use the same set. At least $r$ differences anywhere also
  suffice by the all-position component.
* Otherwise the Hamming distance is below $r$ and all differences
  are at retained times. A difference in $J_y$ contributes at least
  $1/(4\sqrt{mh})$, which is $\Omega(1/(m\beta))$ since
  $h\le\sqrt m$ and $\beta\ge k^{-3/4}$.
* In the remaining case $P_y(t_y)\ne P_x(t_y)$, so some full block
  in that prefix has a nonzero sum of $y_i-x_i$ over its retained
  positions. In this block $z_x$ lies in $[0,\beta k^{3/2}]$ and
  $z_y$ in $[-r,\beta k^{3/2}+r]$. Thus neither list was skipped.
  The residual difference is a constant plus the prefix sum of the
  retained changes, because all omitted bits agree. Lemma 3 supplies
  a differing position on one of the two lists. Its contribution
  using the list on that side and the uniform component on the other
  is at least $1/(4\sqrt{C_1}\,m\beta)$.

This proves (1). In particular a time with a very wide test cannot
be charged as a narrow one simply because its accepted set has holes.

### 6.3 Packing the tests

For test $j$ let $D_j$ be the positive size of the certificate (3)
constructed in §6.2. On an accepting input of the OR, select one passing test
and use its distribution. On a rejecting input mix the test
distributions with probabilities $D_j^2/\sum_\ell D_\ell^2$.
Equation (3) on the selected test gives an OR certificate of size
$\sqrt{\sum_j D_j^2}$. By (1),
$$
 \sum_j D_j^2 \le C^2\sum_j A_j\,m_j/L(m_j)^{3/2}
   =O_{C_0}(n^3/L(n)^{3/2}).
$$
For the last step split lengths at $\sqrt n$. Below it the ratio is
at most $\sqrt n$, above it $L(m_j)\ge L(n)/2$.

Restrictions of the domain preserve (3). For repeated literals,
first use the distributions on occurrences, then add their masses
at the underlying input position. Cauchy–Schwarz shows the geometric
mean of the sums dominates the sum of the geometric means. Complemented
copies differ exactly when their underlying bits differ. Constants
never contribute and their mass can be redistributed arbitrarily
(the no-variable case is constant). This proves the full upper
assertion. In §4 each test has $A_j\le m(H+1)$, and $p=O(n/H)$.
The OR matrix there attains the asserted order within this budget.
This proves Theorem 2.

## 7. A sharp transition for bounded-height parentheses

For even $m$, let $\mathrm{Dyck}_{h,m}$ test $0\le S_x(t)\le h$
for every prefix and $S_x(m)=0$. Let $\lambda(h,m)$ be the norm of
the yes-by-no matrix of all opposite pairs at Hamming distance one.
This equals the best adversary ratio restricted to such pairs. Indeed
after normalizing the maximum filtered norm to one, every entry is at
most one in absolute value. Taking absolute values in the bilinear
form bounds the norm by that of the full adjacency matrix, whose
filters are partial matchings.

**Corollary 4.** There are absolute $c,C>0$ such that, for sufficiently
large even $m$ and $h\ge64L(m)$,
$$
 c m\exp(-C L(m)^3/h^2)\ \le\ \lambda(h,m)
 \le C m\exp(-c L(m)^3/h^2).                              \tag{7}
$$
In particular the nonnegative adversary is linear for
$h=\Omega(L(m)^{3/2})$, and sublinear for $h=o(L(m)^{3/2})$.
The linear regime also gives $\Theta(m)$ bounded-error query complexity.
The sublinear assertion is only about the method.

*Proof.* Write $L=L(m)$, $h_*=\min(h,L^{3/2})$.
For the lower bound use $B=\lfloor h_*/(16L)\rfloor$ and
$d$ maximal with $m_d\le m/2$. For large $m$, $B\ge h_*/(32L)$,
$m_d>m/4$, and $2H_d=8B(d+2)\le h_*$. Prepend $H_d$ opens
and append $H_d$ closes to a word from §3. This fits since
$h_*\le m/2$ for large $m$. Fill the remaining even length with
open-close pairs. The $q=0$ words are accepted, and $q=1$ words
fail the final balance test. Hamming neighbors stay neighbors.
Equation (5) gives the lower bound because
$d/B^2=O(L^3/h_*^2)=O(1+L^3/h^2)$.

For the upper bound we can assume $h\le L^{3/2}$, since $\lambda\le m$.
Take $k=\lceil\log_4 m\rceil$ and use $z(t)=P_x(t)-t/2$, extending
by its last value through $4^k$ leaves. On an accepting word or a
one-bit neighbor of one, the range is at most $R=h+2$. For an
opposite adjacent pair the difference is a single unit step, including
on the extension. Lemma 3 applies with $r=1$ for all sufficiently
large $m$, since $a=O(1+\sqrt k)$. Its lists, restricted to actual
positions, have size at most
$4\cdot4^k\exp(-ck/a^2)\le C' m\exp(-c' L^3/h^2)$
using $h\ge64L$. Use half uniform mass on all positions and half
uniform on the list with the empty-set convention above. Ignore
isolated inputs. Every opposite adjacent pair has a differing bit on
at least one list. The argument for (3), applied only to the entries
of this adjacency matrix, bounds its norm by
$2\sqrt{m\max_x|E_x|}$, where $E_x$ is the restricted list.
This proves (7) after changing constants. For the claim about general nonnegative adversaries apply
(1) with $A\le m(h+1)$ and use $\operatorname{Adv}_+\ge\lambda$.
For very short heights where some parity-adjusted test is empty the
function is constant. $\square$

## 8. A regime with matching query bounds

**Corollary 5.** Consider ordinary Boolean grids with two public times
$1\le s<t<2n$. All edges with tail time below $s-1$ or above $t$ are
present. At most $p$ vertices at time $s$ have a present incoming edge.
Every vertex at times $s,\ldots,t-1$ has at most one present outgoing
edge. There is no further constraint on edges entering time $s$ or
leaving time $t$. Take the worst case over the public times as well
as the unknown edges. For an absolute constant $c_0>0$ and integers
$1\le p\le c_0 n/L(n)^{3/2}$ the query complexities of corner
connectivity in this class are
$$
 Q_{1/3}=\Theta(n\sqrt p),\qquad R_{1/3}=\Theta(np),
$$
where $R$ denotes randomized classical queries. This holds even with
the additional promise that at most one entrance vertex leads to the
sink. Different prefix or suffix paths through one successful entrance
are allowed.

*Upper bounds.* Read both cuts (edges into time $s$ and out of time
$t$) using $O(n)$ queries. Keep the list of distinct entrances,
all reachable, and the exit vertices with a present outgoing edge,
all of which can reach the sink. Each entrance can be tested
deterministically in $O(n)$ queries by following the unique possible
trajectory to time $t$ or to a dead end. This gives the classical
bound. Reversibly storing the computation, phase flipping on success
and undoing gives a phase query to the success bit at the same
asymptotic cost.

For completeness, pad the list to $N=2p$ with dummy failures.
Use the random iteration count analyzed in [Tight bounds on quantum searching](https://arxiv.org/pdf/quant-ph/9605034#page=3),
§§3–4. Choose $j$ uniformly from $0,\ldots,K-1$ with
$K=\lceil2\sqrt N\rceil$. Starting in the uniform state, perform $j$
iterations of the phase query followed by reflection about that state.
Measure an index and verify it. When $1\le v\le p$ entrances succeed,
write $\sin^2\theta=v/N$. In uniform good and bad coordinates the
initial state is $(\sin\theta,\cos\theta)$. The phase flip takes
$(\sin\phi,\cos\phi)$ to $(-\sin\phi,\cos\phi)$. Reflection about
the initial state then sends angle $-\phi$ to $2\theta+\phi$.
Averaging over $j$ gives the success probability
$$
 \frac1K\sum_{j=0}^{K-1}\sin^2((2j+1)\theta)
 =\frac12-\frac{\sin(4K\theta)}{4K\sin(2\theta)}
 \ge\frac38 .
$$
The equality follows by summing cosines in a geometric series.
The inequality uses $\sin(2\theta)=2\sqrt{(v/N)(1-v/N)}\ge 1/\sqrt N$ by padding. Three
independent trials suffice since $(5/8)^3<1/3$. There are no false
positives with zero successes. The resulting query count is
$O(n+nK)=O(n\sqrt p)$.

*Lower bounds.* Section 4 with any $p$ of its centers and the other
strips disabled fits this promise. Indeed even the middle vertices
unreachable from an entrance have outdegree at most one there. In
the OR adversary at most one entrance succeeds. This proves the
quantum lower bound.

For the classical bound place one fixed zigzag of $m=\Theta(n)$
steps alternating $+1,-1$ in each selected strip. Its steps have
independent presence bits and all other middle edges are absent.
Each strip computes AND of its bits. Draw a no input by deleting one
uniform step per strip independently. Couple to a yes input by
restoring the missing step in one uniformly chosen strip. A bounded-error
algorithm run with the same randomness on both inputs must distinguish
their transcripts with probability at least $1/3$, by the difference
in acceptance probabilities. Whenever the transcripts differ it must query the
restored location on the no input. Given the no execution, the
probability of querying that location equals the number of deletions
found divided by $p$, since the restored strip is independent of this
execution. Thus on average it finds at least $p/3$ deletions there.

Fix a strip and condition on the other deletions and on the algorithm's
coins. On the execution with that strip intact, let $l$ be the number
of distinct steps of the strip queried, in order of first query.
The probability of finding its deletion on the no input is $l/m$.
The expected number of distinct queries there is at least
$$
 \sum_{i=1}^l (m-i+1)/m \ge l/2,
$$
since each query is reached if all earlier locations were intact.
Summing over strips gives at least $mp/6$ expected queries on the no
distribution. This proves the classical lower bound. $\square$

## 9. What remains open

The Boolean lower bound still permits query exponents from $3/2$
through $2$. The frontier result rules out a polynomial saving for
algorithms required to produce that entire classical output. A
corner-to-corner algorithm need not do this. Even the weighted lower
bound at larger costs leaves the possibility of a polynomial speedup.
The converse identifies a limitation of a particular route to stronger
lower bounds. It does not decide the unrestricted question on
[PC-015486](https://openrsi.foundation/openrsi-physics/commons/p/PC-015486/).

The accompanying finite verifier checks identities, reductions, and
counterexamples to deliberately changed assertions. The proofs above
establish the quantifiers over arbitrary lengths independently of those
computations.
