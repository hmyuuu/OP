# The support of the whole nullspace of a random regular graph

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and relation to PC-14428

Let $A$ be the adjacency matrix of the uniform labelled simple undirected
$d$-regular graph, with $d\ge3$ fixed and $nd$ even. All asymptotics are
along this sequence. Write
$$
 K=\ker_{\mathbb R} A,\qquad Z=\dim K,\qquad
 U=\{i:\exists x\in K,\ x_i\ne0\},\qquad H=|U|.
$$
Elimination gives the same $Z,U$ over the rationals. In particular
$H=0$ for a nonsingular graph. Throughout, thresholds and multiplicities
are fixed independently of $n$.

**Answer to the card.** With $a_d=\tfrac12 d!((d-1)/d)^d$,
$$
 \Pr(0\in\operatorname{spec} A)\sim a_d n^{-(d-2)}. \tag{1}
$$
The exponent is $d-2$. This statement is already [L, Theorem 1.2](https://arxiv.org/pdf/2612.20674v1#page=1),
submitted after the card's last check. We claim no priority for (1).
The proof below uses technical estimates from that preprint, cited by
their v1 numbering. In particular it depends on the validity of those
estimates. We derive (1) as the first case of a stronger assertion.

**Theorem A (whole support).** For every integer $l\ge1$,
$$
 \Pr(H>l)=O_{d,l}\!\left(n^{-\lceil(l+1)(d-2)/2\rceil}\right).
 \tag{2}
$$
Equivalently the maximum support of a real null vector (zero allowed)
obeys this bound, since a finite union of proper subspaces cannot cover
$K$. A shortest-relation bound alone leaves open the possibility of
another, extended, vector coexisting with twins. The key step here removes
the entire short subspace in a way that commutes with measurements at
the boundary of a deleted matching.

**Theorem B (multiplicities).** For $k\ge1$ both $\Pr(Z=k)$ and
$\Pr(Z\ge k)$ have the form $(c+o(1))n^{-m}$ with positive rational $c$
and positive integral $m$. Section 5 gives a finite minimization and sum
for both, with at most $2k$ active vertices. In particular
$$
 \Pr(Z=2)\sim\Pr(Z\ge2)\sim
 \frac{a_d^2}{2}\left(1+\frac{d^2}{(d-1)^2}\right)n^{-2(d-2)}. \tag{3}
$$
Section 6 also gives the third masses. For each $d$, either sequence of
exponents $m(k)$ eventually satisfies
$$
 m(k+2d-2)=m(k)+d(d-2).
 \tag{4}
$$
The proof supplies a finite set of residual patterns independent of $k$.

**Theorem C (all fixed cubic multiplicities).** Put $d=3$, $k=4a+b$,
$0\le b<4$, $B=8/243$ and
$$
 (P_0,P_1,P_2,P_3)=(1,8/9,104/81,1984/2187).
$$
Then
$$
 \begin{aligned}
 \Pr(Z=k)&\sim n^{-3a-b}\frac{B^a}{a!}P_b,\\
 \Pr(Z\ge k)&\sim n^{-3a-b}\left(\frac{B^a}{a!}P_b+
  {\bf1}_{b=3}\frac{B^{a+1}}{(a+1)!}\right).
 \end{aligned} \tag{5}
$$
Thus $m(k)=\lceil3k/4\rceil$. For example, conditional on at least
three modes, the probability of exactly four tends to $9/257$.
An isolated $K_{3,3}$ explains the extra mass. All graphs, including
disconnected ones, are sampled as in the card.

## 2. Removing short relations without changing boundary data

We first show that for each $D>0$ one can choose $L=L(d,D)$ with
$\Pr(H>L)< n^{-D}$ for all large $n$. We give the transfer of the
erased-matching argument in detail because applying [L, Theorem 1.1]
directly to $H$ would reverse the relevant inclusion.

Let $N_1(S)$ consist of **all** rows having exactly one neighbor in $S$.
A support of a null vector over any field has $N_1(S)=\varnothing$.
This property is preserved by unions. Fix $L\ge4$ with
$(L+1)(d-21/10)/2>D+1$ and take a fixed odd prime $p>d^{L/2}$.
Use [L, Lemma 2.1 and Lemma 3.1](https://arxiv.org/pdf/2612.20674v1#page=4).
For some fixed $\delta>0$, except with probability $o(n^{-D})$ we have

* $|N_1(S)|\ge |S|/10$ for $L<|S|\le\delta n$.
* Every $z\in\mathbb F_p^n$ with $|\operatorname{supp}z|>\delta n$
  and $|\operatorname{supp}Az|\le n^{1/5}$ has oriented-edge law within
  $n^{-1/10}$ of uniform on $\mathbb F_p^2$ in total variation. The
  law samples the ordered values at a uniform oriented edge.

Let $S_0$ be the union of all sets of size at most $L$ with no singleton
row. Its size is at most $L$, since the first union to cross $L$ has
size at most $2L\le\delta n$ for large $n$. Let $V$ be the kernel
supported in $S_0$. Every minor of order $h\le L$ using those columns
has absolute value at most $d^{h/2}$ by Hadamard. A maximal nonzero
minor is therefore a unit over $R=\mathbb Z_{(p)}$, the rationals
whose denominators are prime to $p$. Solving on it gives a free
basis matrix $T$ for $V$ over $R$, with $T_P=I$ on the free coordinates
$P\subset S_0$. The dependent equations are identities over $R$ after
this substitution, so the same basis describes the kernels supported
there over $\mathbb Q$, $\mathbb F_p$ and every $R_i=\mathbb Z/p^i$.
Use empty matrices when $V=0$.

If $H>L$, take a rational null vector outside $V$, subtract $T$ times
its $P$-coordinates, then clear denominators and divide by the gcd.
Choose this primitive integral vector by a fixed rule before marking.
Its reduction is nonzero and vanishes on $P$, hence cannot have support
at most $L$. The singleton estimate forces support $>\delta n$. It
therefore has the required uniform edge law, even on a graph with
many short relations.

### Boundary invariance

For a symmetric matrix $M$ and a terminal set $I$, let $E_I$ be
coordinate inclusion. Over any of the indicated rings consider
$$
 \mathcal R_I(M)=\{(x,f):\exists z,\ Mz=E_I f,\ E_I^t z=x\}.
$$
Suppose $MT=0$, $T_I=0$, $T_P=I_{|P|}$ and $P$ misses $I$. Define
$M^\circ=M+E_PE_P^t$. Then
$$
 \mathcal R_I(M^\circ)=\mathcal R_I(M),\quad
 \{z:M^\circ z=E_I f\}=\{z:Mz=E_I f,\ z_P=0\}. \tag{6}
$$
Indeed multiplication by $T^t$ forces $z_P=0$ in the modified
system. Any original solution can be replaced by $z-Tz_P$ without
changing its terminal values. This works also with any further diagonal
change on $I$. In particular internal choices of pivots cannot affect
the measured relation. We change no random graph law.

### Uniformity throughout a deletion history

Use the scales of [L, (3.5)](https://arxiv.org/pdf/2612.20674v1#page=9).
Write $b_0=d-1$, choose $b_0^{\ell_0}>\max(L,10d)$ and take
$0<\beta<1/10$ so small that $2000d\beta\log d<1/25$. Set
$$
 \alpha=\beta/4,\quad s=\lfloor n^\alpha\rfloor,\quad r=2s,\quad
 N=\lfloor n^\beta\rfloor,\quad R_*=\lceil1000d\beta\log n\rceil,
 \quad J=\lceil(\log n)^2\rceil,\quad q=p^J,\quad Q=\log q.
$$
Mark $s$ uniform edges without replacement with independent orientations.
Use the disjoint tree neighborhoods to radius $R_*+2\ell_0+5$
from [L, §3.2]. The estimate there excludes a superpolynomially small
set of graphs, after which the condition holds for $1-o(1)$ of markings
uniformly. We may additionally require these neighborhoods to miss
$S_0$, at cost $O_d(sL d^{R_*+2\ell_0+7}/n)=o(1)$ per graph.
For the chosen vector, require that each of the $p^2$ ordered pairs
occurs on the marks within $3\sqrt{s\log n}$ of $s/p^2$. The bias
is at most $sn^{-1/10}$ and the variance is $O(s)$ by sampling without
replacement and independent orientation. This costs $o(1)$ by Chebyshev.

Erase the marks and make their endpoints terminals. A step deletes
one terminal and makes its $b_0$ remaining neighbors terminals.
Let $B_j,I_j$ denote the graph matrix and terminal set at step $j$,
$m_j=r+(b_0-1)j$. Consider all histories of at most $N$ steps within
depth $R_*$, carrying along labels. The original $T$ vanishes
at deleted vertices and terminals. For its restriction, still written
$T$, we have $B_jT=0$. Thus (6) applies at
every step with the same transported pivots.

**Claim.** Every nonzero $z$ over $\mathbb F_p$ with
$B_j^\circ z=E_{I_j}f$ is a regular word for the original residual
graph, i.e. it solves the unmodified equations and its residual edge
law is within $2n^{-1/10}$ of uniform.

By (6) the equations hold and $z_P=0$. Extend by zero on deleted
vertices, writing $S=\operatorname{supp} z$. Only deleted and terminal
rows can violate $Az=0$. If $|S|\le L$, $Az=0$ would put $z$ in
$V\bmod p$, impossible by the pivot normalization. There is then
at least one nonzero coordinate adjacent to an exceptional row. For
$L<|S|\le\delta n$ there are at least $|S|/(10d)$ such coordinates
by counting singleton rows. In both cases these coordinates lie at
current terminals or at their children, since deletions proceed outward
and erased edges only join original roots. Each nonzero coordinate
there forces a nonzero grandchild via each of its $b_0$ children,
whose row sum is zero. Repeat $\ell_0$ times. Descendants from distinct
starts at the same level are disjoint, and for starts at different
levels of one terminal tree their final depths differ. The resulting
count exceeds $|S|$ in either case. Thus $|S|>\delta n$. At most
$j+m_j\le n^{1/5}$ rows are exceptional and the loss of $O_d(r+N)$
edges changes the law by $o(n^{-1/10})$. This proves the claim.

In particular the modified words form a subset of the words counted
on the **unmodified** residual graph in [L, Lemma 3.2](https://arxiv.org/pdf/2612.20674v1#page=8).
For the uniform simple residual law with $m$ specified independent
terminals of degree $d-1$ and all other degrees $d$, that bound is
$n^{C(d,p)}p^{-m}$ in expectation for regular words at each fixed
$(x,f)$. It applies whenever we witness a bad boundary array by a
regular word. There is no summation over choices of $P$.

## 3. Excluding a second, extended part of the kernel

Suppose along a subsequence $\Pr(H>L)\ge n^{-D}$. We verify the
hypotheses needed for the entropy contradiction. Call an error
negligible if it is $O_A(n^{-A})$ for every fixed $A>0$. We impose
conditions involving the selected vector only after applying the
uniform matching estimates.

### 3.1. The initial observation

Condition only on the marked edges being an induced matching. Randomly
order the two endpoint lists independently and relabel the rest
uniformly. Under this reference law $B_0$ has the uniform residual
law above and the erased permutation $\pi$ is uniform and independent
of $B_0$, by equal preimage counts. The event retained in Section 2
has reference probability at least $(1-o(1))n^{-D}$. For each
precision $i\le J$ take the actual relation $\mathcal R_{I_0}(B_0)$
over $R_i$, written as $\mathcal L_i$ in coordinates
$u=(x,-f)$ on the left and $v=(-f,x)$ on the right, paired by site.
Restoration imposes $v=\pi u$. Our integral vector gives a compatible
point at precision $J$ with the required first-digit histogram.

We justify the use of the list argument of [L, §§4.2–4.4](https://arxiv.org/pdf/2612.20674v1#page=12)
when the unmodified boundary map has a kernel. The following
properties of the relations depend only on the residual graph.

1. $C=\mathcal L_1$ has dimension $r$ and each nonzero word has
   at least $r/5$ nonzero pairs of coordinates among its $r$ sites.
   Each $\mathcal L_i$ is a free isotropic direct summand
   of rank $r$, reducing onto the preceding one.
2. Either projection of $C$ to a side has codimension at most
   $s^{1/10}$. If one side of a nonzero codeword vanishes outside
   its first $\lfloor s^{7/10}\rfloor$ sites, the other side has
   empirical law within $s^{-1/20}$ of uniform.

On our retained event these hold except for a loss $o(n^{-D})$ in
reference probability. Indeed summing the regular-word estimate over
all arrays of weight at most $r/5$, including zero, costs at most
$n^C 2^r p^{-3r/5}$ (here and below $C$ in $n^C$ denotes a constant).
By the claim this excludes a nonzero modified preimage of zero as
well. The modified interior system has at least $r$ degrees of freedom.
Symmetry makes its image isotropic for the difference of the two
standard sums of alternating forms on the site pairs, by
$z^t B_0^\circ z'=(B_0^\circ z)^t z'$. Thus its dimension is exactly
$r$ and its interior equations have full row rank. An invertible
minor modulo $p$ remains a unit at all precisions. Solving on this
minor and taking a unit minor of the injective boundary map gives
the asserted free summands and reductions. By (6) these are intrinsic
to $B_0$. The ordinary dual of $C$ has the same distance by the
signed coordinate swap identifying the symplectic dual with it.

The expected number of regular words with one side zero is at most
$n^C$ by the same array bound. A projection deficient by more than
$s^{1/10}$ would give at least $p^{s^{1/10}}-1$ distinct nonzero
words on the retained event. For the histogram condition, the array
bound and the multinomial tail bound give at most
$n^C p^{2\lfloor s^{7/10}\rfloor}\exp(-c_p s^{9/10})$ for either
direction. Both costs are negligible.

For precision about the list step, condition the reference residual
law **only** on properties 1–2, if they have positive probability.
This leaves $\pi$ independent. The estimate [L, Lemma 4.2] uses
the distance of the dual, dimension, and the two projection and
histogram conditions in its proof of (4.4). These have all been
verified. The subsequent lift test [L, (4.5)–(4.6)] uses the free
isotropic summands and the matching graph. In particular it tests
existence in the relation, without counting interior extensions.
Here is how the probabilistic quantifiers in [L, Proposition 4.3]
transfer. At a prefix take the conditional law of the next quadratic
form for **this** residual law. Let $M_i$ be the expectation over
$\pi$ of the count of distinct compatible typical first digits
admitting a lift to level $i$. Then $M_{i+1}\le M_i\le n^{B_*}$ by
[L, Lemma 4.2]. The list construction and conditional estimate
[L, (4.7)] apply to any such next-form law independent of $\pi$.
With off-list probability $b$, its contribution to the conditional
mean of $M_{i+1}$ is at most $bM_i/p+n^{-D-5}$. Indeed the high-rank
Fourier estimate there is on $C$ and the offset is fixed given prefix,
first digit and permutation. Neither involves a choice of interior
solution. The list has at most $\exp(O(r\log n))$ choices per step.

Weight $M_i$ by $p$ to the power of the number of off-list steps so
far, capped at $u_*=\lceil(D+B_*+3)\log_p n\rceil$. The expected
increase per step is at most $p^{u_*}n^{-D-5}$ by the last inequality
and monotonicity on listed steps. The probability of hitting the cap
and having a compatible typical point is at most
$p^{-u_*}n^{B_*}+Jn^{-D-5}=o(n^{-D})$. Below the cap the log number
of final relations is $O(r^2+Jr\log n+u_* r^2+J)=O(r^2\log n)$
by encoding the initial space and arbitrary off-list lifts with
$O(r^2)$ symbols each. Unconditioning can only decrease the absolute
exception probability within properties 1–2. This use of the proof of
the list bound avoids assuming injectivity for $B_0$ itself.

### 3.2. Deletions and intrinsic charts

Retain the event from Section 2 with properties 1–2 and the final
relation in that deterministic list. It has probability at least
$n^{-D}/2$. Run $N$ uniform terminal deletions with fresh uniform
relabelings of terminals and other vertices separately. Condition also
on staying within the depth bound. The loss conditional on any retained
start is at most
$r b_0^{R_*}(\sum_{j<N}m_j^{-1})^{R_*}/R_*!\le n^{-50\beta}$
by a union bound on branches and ordered expansion times.
The final conditioning event lies in valid histories (independent
terminal sets) and has probability at least $n^{-D}/3$.

Write $\nu_j$ for the resulting residual laws. Their densities against
the respective uniform residual laws are bounded by $3n^D$. With
$K_j$ the mean relative entropy of the ordered child tuple conditional
on $B_{j+1}$ against uniform ordered distinct terminals, one has
$\sum_{j<N}K_j\le\log(3n^D)$. These are the change-of-law bounds of
[L, Lemma 5.1](https://arxiv.org/pdf/2612.20674v1#page=17).
On reversing a valid step every finer graph allows the same records
of the parent name, relabelings and child order. Hence under the
reference law given validity the last graph and reverse records are
independent uniform, and similarly for any prefix. The density bound
follows by dropping subsequent restrictions, and the chain rule in
reverse order bounds the sum of the conditional divergences by the
full divergence. Before depth conditioning the next parent was uniform
given the graph, so its joint law with the graph is within
$O(n^{-50\beta})$ of that sampling rule afterwards.

For a residual graph $B=B_j$ use a uniformly ordered core $I_*$ of
$a=J$ terminal names. Over $\mathbb F_p$ let
$$
 D_I=\{x:(x,0)\in\mathcal R_I(B)\},\qquad I=I_j.
$$
Test injectivity of $x\mapsto x_{I_*}$ **on $D_I$**. On success
take the first subset of core positions giving a bijection to its
coordinate space and let $\Lambda$ be the diagonal indicator on the
core. For modified source $g=f+E_{I_*\to I}\Lambda x_{I_*}$ define
$W$ by $x=Wg$ over $R_J$. Here $E_{I_*\to I}$ inserts the indicated
coordinates into the terminal list. Use a failure symbol and zero
matrix if the test or graph representation fails.

On our histories, except with negligible probability, this gives
a symmetric matrix with the same interpretation after reduction mod
$p$. Indeed a nonzero modified kernel vector vanishing on the core
would give a regular word with zero source and zero core values,
of probability at most $3n^{D+C}p^{-a}$ by the density and array
bounds. Off this event, the modified kernel evaluates injectively on
the core, with terminal image $D_I$ by (6). Adding the chosen terminal
diagonal to $B^\circ$ makes it invertible mod $p$. Pair a putative
kernel vector with the old kernel to force its selected coordinates
to vanish, then use core injectivity. The determinant is a unit over
$R_J$. Thus $W$ is the terminal block of that inverse by (6), and
is determined by the graph and ordered core alone. This last fact
is essential when conditioning on the finer graph without its history.

Use the next $v$ random terminal positions $V'$ and let
$S=(I_*,V')$, $C_v=(\Lambda,W_{SS})$, $F_j(v)=H_{\rm Sh}(C_v)$,
where $H_{\rm Sh}$ is Shannon entropy in nats. Positions in a sample
are reported without vertex names. We have the three inputs
$$
 F_0(r-a)=O(r^2\log n),\tag{7}
$$

$$
 \max_{0\ne\lambda\in\mathbb F_p^{a+v}}
 |\mathbb E(e_p(\lambda^t W_{S,i})\mid C_v)|\le n^{-\gamma},
 \qquad a+v\le m_j^{3/4},\tag{8}
$$

$$
 F_j(v+1)\ge H_{\rm Sh}^*(C_v^{\rm fine},Y)-o(1).
 \tag{9}
$$
In (8) $i$ is a fresh uniform terminal outside $S$,
$e_p(t)=\exp(2\pi\mathrm i t/p)$, and the bound holds off an
exception of negligible probability, uniformly in the stage and
size. In (9) the star samples the finer graph and actual ordered
children $I'$ first, then $S$ uniformly from their complement,
$a+v+1\le m_j$. With $W$ on the finer side,
$Y=(W_{S,I'}\mathbf1,\mathbf1^t W_{I'I'}\mathbf1)$.

For (7) encode the ordered terminal list and core decision along
with the initial listed relation, using only $O(r\log r+a)$ extra
nats. For (8), except on a negligible event every regular word with
source of weight at most $m^{3/4}$, $m=m_j$, must have terminal
values within $m^{-1/16}$ of uniform in total variation. The union
bound is at most
$3n^{D+C}\exp(O_p(m^{3/4}\log m)-c_p m^{7/8})$ by the array bound
and the ordinary binomial tails for value frequencies. For any
nonzero $\lambda$, solve the diagonally corrected modified system
with source $E_S\lambda$ mod $p$. Its solution is nonzero, and (6)
and the claim give a regular word for the original system with source
supported on $S$. By symmetry its $i$-th value equals
$\lambda^t W_{S,i}$. Averaging over $i$ costs at most
$(2m^{-1/16}+|S|/m)/(1-|S|/m)$ in character bias. Conditioning on
$C_v$ and using Markov on the conditional exceptional probability
gives (8), e.g. with $\gamma=\alpha/40$.

For (9) put the deleted parent $u$ last in the coarse sample.
The total variation error above costs $o(1)$ in entropy since the
log alphabet is $O(m_j^2 Q)$, by the entropy continuity bound.
Excluding a parent or the fixed number of children from core sampling
inflates core failure probabilities by at most two for large $n$.
On success on both sides, write $W'$ for the coarse observed block
on $(S,u)$ and extend each core diagonal by zeros on $S$. Then
$$
 \binom{x_S}{-t}=W'\binom{f_S+\Lambda_{\rm coarse} x_S}{f_u}
 \quad\Longleftrightarrow\quad
 \exists w:\ B_{j+1}w=E_S f_S+t\mathbf1_{I'},\quad
 w_S=x_S,\quad \mathbf1_{I'}^t w=f_u. \tag{10}
$$
Here and below names are identified across relabelings. This is the
block equation for the unmodified graph with parent value $-t$,
using the intrinsic chart and all omitted sources zero. It holds
over both rings separately. With $t=f_S=0$ and unrestricted $f_u$
over the field, the left side recovers the core image of the finer
kernel, hence its chosen diagonal. Over $R_J$ substitute
$f_S=g-\Lambda_{\rm fine}x_S$. The map $(g,t)\mapsto(x_S,f_u)$
now has upper left block $W_{SS}$ and last column $Y$ by the
finer chart. This recovers the entire starred observation. Failure
costs $o(1)$ by the same alphabet bound. No interior inverse of
the unmodified graph was used.

## 4. Closing the entropy argument

For clarity we spell out the interface to the analytical part of [L].
The observation is a symmetric array fixed by the graph and ordered
core, with no dependence on the subsequent ordering of the other
terminals. Thus after fixing the core, fresh positions are exchangeable
under uniform sampling. These facts, (7)–(9), and the bounds on $K_j$
are sufficient. We give the summation below to identify exactly where
each input enters.

At one stage omit the stage index, set $f(v)=F(v+1)-F(v)$, and form
$\bar F$ by omitting the $v$ noncore diagonal entries before taking
entropy. Put $t(v)=\bar F(v+1)-\bar F(v)$, $\rho(v)=t(v)/v$ for
$v\ge1$, extending both entropies constantly after exhausting the
sample. Let $X_i$ be the column restricted to $S$ for the $i$-th of
$b_0$ fresh positions. With conditional entropies given $C_v$ write
$g=H_{\rm Sh}(X_1\mid C_v)$,
$T_X=b_0g-H_{\rm Sh}((X_i)_i\mid C_v)$ and
$G=H_{\rm Sh}(\sum_i X_i\mid C_v)-g+T_X$. Define
$$
 E(v)=\binom{b_0}{2}\rho(v)+b_0 f(v)-\sum_{i=0}^{b_0-1} f(v+i).
$$
Use [L, Lemmas 7.1–7.2 and Proposition 7.3](https://arxiv.org/pdf/2612.20674v1#page=24).
Here $\rho$ decreases weakly, $g\le t$, $E\ge0$, and when the tuple
is available $E\ge T_X$ and $G\ge0$. The deletion inequality is
$$
 F_j(v+1)-F_{j+1}(v+1)\ge
 \tfrac12 G_{j+1}(v)-C_d\left(E_{j+1}(v)+1+
 vQK_j+\frac{(a+1)v^2Q\sqrt{K_j}}{m_{j+1}}\right)
 \tag{11}
$$
for $a+1\le v\le m_j-a-1$. In using that proposition the comparison
of the actual and uniform child laws has relative entropy $K_j$,
since they share the finer graph law and use the same conditional
sample from the complement. The coupling in its (7.7) changes only
the sampled rows and columns when the core agrees, since $W$ is
intrinsic. Its centered information in §7.3 is likewise fixed given
the graph, core and sample. The last step of that proposition uses
[L, (5.8)], supplied here by (9). This checks the transfer of (11)
even for histories carrying an invisible kernel.

Let $j_0=\lceil r^{3/2}\rceil$. Average (11) on $r/4\le v\le r/2$
up to $j_0$. The average of $E$ is $O_d(Q)$ by cancellation of shifted
$f$ sums and $t(v)\le(a+v)Q$. Since
$\sum\sqrt{K_j}/m_{j+1}=O(\sqrt{\log n/r})$ by Cauchy–Schwarz,
the total error is
$O(j_0 Q+rQ\log n+(a+1)r^2 Q\sqrt{\log n/r})=o(r^2)$.
Thus (7) bounds $F_{j_0}(v+1)$ by $O(r^2\log n)$ at some such $v$.

For the rest of Section 4 write $b_v=\binom{v+1}2$ and
$B_j(v)=F_j(v+1)/b_v$, using a bar for the diagonal-deleted version. Then
$\rho_j(v)\le\bar B_j(v)\le B_j(v)\le\bar B_j(v)+2Q/v$ and
$\bar B_j$ is nonincreasing by the weighted average formula for
its increments. With $\Pr(W_0\ge z)=z^{-10}$ for $z\ge1$, use
$w_v(u)=\Pr(\lfloor uW_0\rfloor=v)$ and
$\Phi_j(u)=\sum_v w_v(u)B_j(v)$. In particular
$\Phi_{j_0}(r)=O(\log n)$.

Apply [L, Lemma 8.1, (8.5)–(8.6)](https://arxiv.org/pdf/2612.20674v1#page=28)
to these entropy sequences. The hypotheses used in the summation by
parts are monotonicity of $\rho$, $E\ge0$, $0\le F-\bar F\le vQ$
and $f-t\le Q$, the last from the entropy of one added diagonal.
In particular for any fixed $C'>0$ we can choose a fixed $M>0$
large enough that
$$
 \Phi_j(u)-\Phi_j(\sqrt{u^2+M})\ge
 C'\sum_v w_v(u)E_j(v)/b_v-O_{d,M}(Q/u^3)\qquad (u\ge r).
$$
Indeed (8.5) bounds the sum by a constant times the same nonnegative
weighted drop of $\rho$ divided by $u^2$ that (8.6) multiplies by
$cM$. Take $C'=C_d+1$ for (11). Put
$u_j^2=r^2+M(j-j_0)$. Average (11) with weights $w_v(u_j)/b_v$ over
its valid interval and apply this last inequality at the finer stage.
The loss from omitted sizes is $O(Q(u_j/m_j)^{10})$ since
$B_j(v)=O(Q)$ for $v\ge r$. We obtain
$$
 \Phi_j(u_j)-\Phi_{j+1}(u_{j+1})
 \ge \tfrac12\sum_{v\ \mathrm{valid}}\frac{w_v(u_j)}{b_v}
 (G_{j+1}(v)+E_{j+1}(v))-R_j,
$$
where $\sum R_j=O(\log n)$. To see this, the terms to sum up to
constant factors are
$$
 u_j^{-2}+Q u_j^{-3}+QK_j/u_j+
 (a+1)Q\sqrt{K_j}/m_{j+1}+Q(u_j/m_j)^{10}.
$$
The first sum is $O(\log n)$, the next three total
$O(Q/r+Q\log n/r+(a+1)Q\sqrt{\log n/r})=o(1)$, and the last
is $O(Q(r^{10}j_0^{-9}+r^{-8}))=o(1)$ by splitting at $r^2$.

Consequently $\Phi_j(u_j)=O(\log n)$ throughout. For
$2u_j\le v\le3u_j$ monotonicity of $\bar B_{j+1}$ gives
$\bar B_{j+1}(v)=O(\log n)$ since the sampling mass at or below
$v$ at scale $u_{j+1}$ is bounded below. Thus $g\le t=O(v\log n)$
at that finer stage. Here $(a+3u_j)/m_{j+1}^{3/4}=O(r^{-1/8})$,
so (8) applies uniformly. The columns have identical conditional
laws, dimension $a+v\ge n^\alpha$, and
$g\le (a+v)Q/2$ eventually. [L, Lemma 6.1](https://arxiv.org/pdf/2612.20674v1#page=21)
gives $G+E\ge G+T_X\ge\eta\log n$ for a fixed $\eta>0$.
This interval carries a fixed positive mass and $b_v=O(u_j^2)$
there. Since $N/r^2$ grows as a positive power of $n$, the gains
sum to $\Omega((\log n)^2)$, contradicting the initial bound,
summed losses and nonnegativity of the final entropy. This proves
the asserted cutoff at precision $D$.

To finish (2), choose $D>\lceil(l+1)(d-2)/2\rceil$ and $L>l$
as above. If $l<H\le L$, the actual union $U$ has no singleton row.
For fixed $h$ the expected count of such $h$-sets is
$O_{d,h}(n^{-\lceil h(d-2)/2\rceil})$ by [L, Lemma 2.1],
also immediate from the cost in Section 5. Sum over $l<h\le L$.
This proves Theorem A.

## 5. A finite formula for the complete kernel

A pattern $F$ has a distinguished set $S$ of $h$ active vertices,
some simple edges inside it, and a set $W$ of exterior vertices. Retain
only edges incident to $S$. Every vertex of $S$ has degree $d$ and
each $w\in W$ has degree $2\le t_w\le d$. Let $M_S$ have all rows
of the adjacency matrix of $F$ and just the columns of $S$. Write
$z(F)=h-\operatorname{rank}_{\mathbb Q}M_S$. Impose both tests below.

* **Activity.** For each coordinate of $S$, some vector of $\ker M_S$
  is nonzero there.
* **Closure.** Let $W_d=\{w:t_w=d\}$. Adjoining the columns of $W_d$
  to $M_S$ preserves nullity. These columns are fully specified since
  they have no edges left to add.

Use isomorphisms preserving the distinguished set, and include the
empty pattern with cost zero and weight one when needed. For
$e=|E(F)|$ define
$$
 m(F)=e-h-|W|=\frac{(d-2)h+\sum_{w\in W}(t_w-2)}2,
 \qquad c(F)=
 \frac{(d!)^h\prod_{w\in W}(d)_{t_w}}
 {d^e |\operatorname{Aut}(F,S)|}. \tag{12}
$$
Here $(d)_i=d!/(d-i)!$. Each graph with $H=h>0$ gives a unique
such pattern on $U$ up to isomorphism, with $z(F)=Z$. Indeed all
null vectors are supported in $U$, which gives both tests and excludes
singleton rows.

**Pattern law.** For each fixed nonempty pattern satisfying both tests,
the probability that it is the pattern of $U$ is
$(c(F)+o(1))n^{-m(F)}$.

First count copies with distinguished active set, allowing extra
kernel vectors. Give each label $d$ distinguishable ports and pair
the $nd$ ports uniformly. Conditioning on simplicity gives the required
law because each simple graph has $(d!)^n$ representations. There are
$(n)_{h+|W|}/|\operatorname{Aut}(F,S)|$ distinct placements.
For each placement, assign the incident edges to distinct ports in
$(d!)^h\prod_w(d)_{t_w}$ ways.
The specified pairs have probability
$\prod_{i=1}^e(dn-2i+1)^{-1}$. In a simple completion different port
assignments are disjoint. All specified edges have a saturated end.
The residual degree sequence is bounded with all but $O(1)$ degrees
$d$, so the simplicity probabilities before and after specification
both tend to $\exp(-(d^2-1)/4)$ by [J, Corollary 1.5](https://arxiv.org/pdf/math/0609802#page=4).
Their ratio tends to one. This proves the copy expectation, also
for arbitrary fixed patterns satisfying the degree conditions alone.

Each copy forces $S\subseteq U$ by activity. If $U$ is larger,
closure implies the incident graph $F'$ on $U$ contains at least
one new edge, since otherwise $U\setminus S\subseteq W_d$.
We claim $m(F')\ge m(F)+1$. Let $a_0$ count new edges between old
vertices, $a_1$ those from old to new. Subtracting the costs gives
$$
 a_0+\frac{a_1}2+
 \frac12\sum_{v\ \mathrm{new}}(\deg_{F'}v-2).
$$
All terms are nonnegative. If $a_0=a_1=0$, a new edge requires a
new active vertex of degree $d>2$. Thus the integral difference is
positive. For bounded $H$ there are finitely many possible enlargements
and boundedly many subcopies in each, so these contribute
$O(n^{-m(F)-1})$ to the expectation. For unbounded sizes choose a
fixed cutoff so large that (2) beyond it is $O(n^{-m(F)-h-2})$.
There are at most $\binom nh$ copies since the active set determines
all incident edges. This bounds the remaining contribution. When
$S=U$ the count is one. The pattern law follows.

For the exact event minimize $m(F)$ over both tests, $h\le2k$ and
$z(F)=k$. For the tail replace equality by $z(F)\ge k$. In either
case sum $c(F)$ over minimizing isomorphism types. A disjoint union
of $k$ twin pairs with private sets of $d$ exterior neighbors gives
cost $k(d-2)$, nullity $k$ and both tests. Larger $h$ is negligible
by (2) with $l=2k$. This proves the finite formula. If labelling just
$S$, use the denominator $d^e h!\prod_R n_R!$, summing over all such
labelled patterns with unordered exterior rows. Here $n_R$ counts
rows with the same neighborhood $R\subseteq S$. This is exactly
orbit counting and explains the factorials used in the verifier.

### Separating complete bipartite components

Put $t=2d-2$, $D_0=d(d-2)$ and
$B_d=(d!)^{2d}/(2(d!)^2d^{d^2})$.
An isolated $K_{d,d}$ contributes $t$ modes since its adjacency
matrix has rank two. Its cost is $D_0$ and its weight is $B_d$
since its two sides can be interchanged. In a closed pattern every
vertex of this component is active. Any omitted vertex would be
saturated, and its difference with a second vertex on the same side
would violate closure. Removing all $j$ such components leaves
a pattern $F_0$ with both tests and
$$
 z=jt+z_0,\qquad m=jD_0+m_0,\qquad
 c=\frac{B_d^j}{j!}c(F_0). \tag{13}
$$

**Rank bound.** If $F_0$ contains no such component, then
$h_0\le(d-1)\operatorname{rank} M_{S_0}$, using $S_0$ here for its
active set. In particular $m_0\ge (d-1)z_0/2$.

To prove this, take the hypergraph on active coordinates whose
hyperedges are the nonempty row supports. Ranks add over connected
components. In one component choose an initial row, then repeatedly
a row meeting the covered set and adding at least one new point until
covered. The chosen rows are independent. If the component rank is
$r'$, its order is at most $1+(d-1)r'$. To attain this upper bound
the chosen rows must form a basis, each of size $d$, growing by one
intersection at every addition after the first. Their bipartite
incidence graph is a tree. Any subfamily of $s'\ge2$ chosen rows
has at least $(d-2)s'+2>d$ coordinates incident to exactly one
of them. Indeed each incidence forest component with $u$ rows has
$(d-1)u+1$ coordinates and only $u-1$ incidences in excess of one
per coordinate. A linear combination with all these coefficients
nonzero cannot vanish on those leaves. Hence every nonzero row
in the component repeats one chosen row. A leaf coordinate has
column sum $d$, forcing its row to occur $d$ times. No other chosen
row can intersect that row, so the connected component is a single
$d$-set with identical columns. In the graph those $d$ vertices
are independent with the same $d$ neighbors, forcing an isolated
$K_{d,d}$. All of it must be active by closure, since any two of
its opposite-side vertices also give a null difference. This is
excluded in $F_0$. The rank bound follows, and substitution into
(12) proves the cost bound.

Write $k=at+b$, $0\le b<t$. The trial of $a$ complete bipartite
components and $b$ private twin pairs costs $aD_0+b(d-2)$.
For either minimum write $j=a+i$ in (13). Then
$$
 z_0\ge b-it,\quad iD_0+m_0\le b(d-2),\quad
 m_0\ge(d-1)z_0/2.
$$
In particular $i\le b/d$ and $i\ge-b(d-3)/2$ since
$(d-1)t/2-D_0=1$. This bounds $i$, then $m_0,h_0$ in terms of
$d$ alone. Once $a\ge\lceil b(d-3)/2\rceil$, the nonnegativity
of $a+i$ imposes no further restriction. The residual minimum of
$iD_0+m_0$ is independent of $a$ (use $z_0=b-it$ for the exact
event). The earlier $2k$ cutoff can be omitted here by (12) and
the trial cost. This proves (4) and gives the weights by (13).
For $b=0$ the unique minimizer consists solely of $a$ copies of
$K_{d,d}$, for either event.

## 6. The first three multiplicities

For $0\le b\le3$ put
$$
 P_b(d)=\frac{(d!)^{2b}}{2^b b!}
 \sum_{J'}
 \frac{[d(d-1)]^{w}}{d^{4|E(J')|+2w}\prod_{i=1}^b r_i!},
 \qquad r_i=d-2\deg_{J'}(i),\quad w=\sum_i r_i. \tag{14}
$$
Sum over simple graphs $J'$ on $[b]$ with all $r_i\ge0$, including
the empty choice for $b=0$. The construction replaces each vertex
by two twins and each edge by all four edges between their pairs.
Each pair has $r_i$ private exterior neighbors. Every exterior row
meets two columns. The sums of the two coordinates in every pair
must be zero. Indeed each positive $r_i$ forces this, and a zero
$r_i$ requires $b=3,d=4$ and degree two. For a path either endpoint
forces the middle pair sum to vanish by its internal row. For a
triangle the three pair sums satisfy all three pairwise zero-sum
equations, so all vanish. Thus the only freedom is one difference
per pair. The pairs are intrinsic, since an equality across pairs
would give a further null direction. The cost is $b(d-2)$.
Counting pairings of the active labels and the repeated exterior
rows as in (12) gives (14).

A useful elementary fact is that distinct nonzero binary columns of
equal sum $d$ and rank $r'$ lie in an affine space of dimension
$r'-1$. Project onto $r'-1$ coordinates injective on its direction
space. There are at most $2^{r'-1}$ distinct columns. When there
are exactly $r'$ types, they are independent, so activity requires
at least two copies of each. Identical columns are twins, with no
internal edge within a class. Between two classes all edges are
present or all absent by symmetry.

For $Z\ge1$ the only competitive support has size two, with identical
columns, giving $P_1(d)=a_d$. This proves (1), also directly by the
pattern law. For $Z\ge2$ it suffices to consider $h\le4$. Rank one
would mean $h\ge3$ twins of cost $(d-1)h-d\ge2d-3$.
Rank two therefore requires $h=4$ with two pairs. The cost cap
forces every exterior row to have size two, so it meets just one
pair. The two choices of $J'$ in (14) have relative weights
$1$ and $d^2/(d-1)^2$. This proves (3), including the case of a
square inside the active set.

Now consider $z(F)\ge3$ at cost $\le3(d-2)$, so $4\le h\le6$.
Rank one implies cost at least $3d-4$, above the cap.
For $h=5$ rank two forces classes of sizes two and three. At least
$d-2$ external rows meet the triple and each has size at least
three. By (12) equality is necessary. Thus the internal graph is
$K_{2,3}$, and the remaining rows meet only the pair or only the
triple, with respective counts $d-3,d-2$. For $d=3$ closure fails,
since the last exterior vertex completes $K_{3,3}$. For $d\ge4$
both tests hold and the mass is
$$
 M_d=\frac{(d!)^5 (d)_2^{d-3}(d)_3^{d-2}}
 {12\,d^{5d-6}(d-3)!(d-2)!}. \tag{15}
$$

For $h=6$ all exterior rows have size two. Rank two would require
two classes of total size six, the larger of size at least three.
This class has no exterior neighbors, forcing at least $d$ vertices
in the other class. Only $d=3$ and $K_{3,3}$ work, giving four
modes. For rank three with three types, all classes are pairs
and (14) applies.

It remains to rule out four distinct types at rank three. Under
the affine projection they fill a binary square. Every row on
the types is an affine binary function on that square, hence is
constant or a coordinate or its complement (evaluate at the four
corners). The all-one row is impossible since its size would be
six and an internal row misses its diagonal. Every nonempty row
therefore selects exactly two types. All four sides occur because
both coordinates occur by the projection, and equality of column
sums forces the two opposite counts in each direction to agree.
A class of size at least three then forces $d=3$ and has all three
remaining vertices as common neighbors, making the rank two.
Otherwise the sizes are $2,2,1,1$. Each double class has only
internal neighbors, so $d\le4$. At $d=4$ a vertex in such a class
sees all three other types, impossible. At $d=3$ the double classes
must be opposite on the square as no row has size four. All
nonempty rows now have size three, so the graph on these six
vertices is cubic. Each double class must see the other double
class and one singleton. They see different singletons by degree,
and the singletons must be adjacent to finish their degrees.
This is $K_{3,3}$, again rank two.

We conclude that for $d\ge4$
$$
 \Pr(Z=3)\sim\Pr(Z\ge3)\sim
 \big(P_3(d)+M_d\big)n^{-3(d-2)}.
$$
At $d=3$ the three-mode mass is $P_3(3)$ and the four-mode
mass at the same cost is $B_3$. The list exhausts all cases
through this cost for these events.

## 7. All cubic multiplicities

For $d=3$, after removing $j$ copies of $K_{3,3}$, the rank bound
in Section 5 gives $m_0\ge z_0$. Write $k=4a+b$. In a competitive
pattern $j=a+i$ satisfies $0\le i\le b/3$ by Section 5. For $i=0$
we must have $m_0=z_0=b$. For $b=0$ this is the empty pattern,
and for $b=1,2,3$ the preceding classification gives precisely
the twin constructions with mass $P_b(3)$ after excluding complete
bipartite components. The only other case is $b=3,i=1$ and
$m_0=0$, contributing only to the tail. For three pairs in (14)
the allowed graphs are the empty graph and the three one-edge
graphs. Thus $P_3(3)=(8/9)^3(1+3\cdot9/4)/6=1984/2187$.
Equation (13) yields (5). In particular a singular cubic graph
has two or more zero eigenvalues with conditional probability
asymptotic to $13/(9n)$ by (1) and (3).

## 8. Verification and references

All limits above follow from the proof with the cited analytical
inputs. The finite checks are independent arithmetic tests of
the counting, rank and boundary identities. They do not certify
the entropy estimates or the asymptotic quantifiers.

* [L] [*Singularity of random regular graphs*, arXiv:2612.20674v1](https://arxiv.org/abs/2612.20674v1),
  submitted 13 December 2026. In particular the argument uses
  Lemmas 2.1, 3.1, 3.2, 4.2, 6.1, 7.1, 7.2 and 8.1, the tree
  estimate of §3.2, and the indicated steps of the proofs in
  §§4–5 and 7. Theorem 1.2 supplies the independent prior answer
  to the card.
* [J] [*The probability that a random multigraph is simple*, arXiv:math/0609802](https://arxiv.org/abs/math/0609802),
  Corollary 1.5.
