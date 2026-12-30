# Finite triangle sums and cluster volume at criticality on the six-dimensional lattice

**PC-90709 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Consider independent nearest-neighbour bond percolation on $\mathbb Z^6$.
Write $B_r=[-r,r]^6\cap\mathbb Z^6$, use the sup norm, and put
$S=|C(0)|$, allowing infinity. Write $\tau_p(x)=\mathbb P_p(0\leftrightarrow x)$ and
$t_{p,r}(x)=\mathbb P_p(0\leftrightarrow x\text{ inside }B_r)$, extended by zero.
Use natural logarithms, $L(s)=1+\log s$ for $s\ge1$, and define

$$
\begin{aligned}
 F_p(n)&=\mathbb E_p(S\wedge n),&
 A_p(n)&=\max_{1\le j\le n}\sqrt j\,\mathbb P_p(S\ge j),\\
 U_p(m)&=\sup_{|D|=m}\sum_{x\in D}\tau_p(x),&
 D_p(r)&=\sum_{x,y} t_{p,r}(x)t_{p,r}(y-x)t_{p,r}(y).
\end{aligned}
$$

In $D_p$ each factor has its own box centred at the starting vertex of that connection. Each summand is a product of probabilities. All three factors are computable from one free box. The relation $\lesssim$ permits a fixed multiplicative constant independent of the running size or distance to the target parameter. Milestone 2 asks for $\mathbb P_{p_c}(S\ge n)\lesssim n^{-1/2}L(n)^\gamma$ for some finite $\gamma$.

**Theorem 1.** For each fixed $0<p<1$ and all positive integers $n,m,r$,

$$
 \sqrt n\,\mathbb P_p(S\ge n)
 \le F_p(n)/\sqrt n \ \le C_p D_p(16n)L(D_p(16n)), \tag{1}
$$
$$
 U_p(m)\le C m^{1/3} A_p(m)^{4/3}, \tag{2}
$$
$$
 D_p(r)\le C L(|B_r|) A_p(|B_r|)^4. \tag{3}
$$

In particular **Milestone 2 is equivalent to either one** of the following conditions at $p_c$.

* $D_{p_c}(r)$ grows at most polylogarithmically.
* $U_{p_c}(m)/m^{1/3}$ grows at most polylogarithmically.

One can equally use the full-space triangle with $x,y,y-x\in B_r$ in the first condition. No correlation length comparison or critical continuity hypothesis is required. More precisely, $U_p(m)\lesssim m^{1/3}L(m)^b$ for $b\ge0$ gives $D_p(r)\lesssim L(r)^{1+3b}$, and $D_p(r)\lesssim L(r)^a$ for $a\ge0$ gives $F_p(n)/\sqrt n\lesssim L(n)^a L(L(n))$ (a constant suffices for $a=0$).

**Corollary (preservation of the triangle exponent).** For any fixed $0<p<1$ and each $a\ge0$, define $\widetilde D_p(r)$ by replacing $t_{p,r}$ in $D_p(r)$ with $\tau_p\mathbf1_{B_r}$. Then the following bounds are equivalent with the **same** $a$.
$$
 D_p(r)\lesssim L(r)^a
 \quad\Longleftrightarrow\quad
 \widetilde D_p(r)\lesssim L(r)^a
 \quad\Longleftrightarrow\quad
 \Delta_{p-t}\lesssim L(1/t)^a\quad(t\downarrow0),\qquad
 \Delta_s=(\tau_s*\tau_s*\tau_s)(0).
$$
Either gives $\sum_x\tau_{p-t}(x)\lesssim t^{-1} L(1/t)^a L(L(1/t))$, again with the iterated logarithm removable at $a=0$. This corollary uses a first-exit argument following the differential inequality.

**Theorem 2.** If for some $b\ge0$ and $K<\infty$

$$
 \tau_p(x)\le K(1+\|x\|)^{-4} L(1+\|x\|)^b, \tag{4}
$$

then
$$
 F_p(n)/\sqrt n \ \le C_{p,K,b} L(n)^{1+3b/2}. \tag{5}
$$

If also $\sum_{B_r}\tau_p\gtrsim r^2 L(r)^b$ for all sufficiently large $r$, then
$$
 F_p(n)/\sqrt n \ \gtrsim L(n)^{3b/4}. \tag{6}
$$
For any fixed $d_0>2+3b/2$ and all large $n$ there is an integer $j\in[n/L(n)^{d_0},n]$ with
$$
 \sqrt j\,\mathbb P_p(S\ge j)\gtrsim L(n)^{3b/4}. \tag{7}
$$

Thus under the card's **unproved** two-point prediction at $p_c$ the upper log power is $15/14$ and a lower log power $1/28$ holds in every window $[n/L(n)^3,n]$ at some index. In fact the predicted two-point law gives $D_{p_c}(r)\asymp L(r)^{8/7}$ as shown below. The spatial argument improves on applying (1) even with this order of the triangle known.

### What changes relative to existing arguments

The last-exit step below starts from [the triangle differential inequality paper, §2, Lemma 2.1](https://arxiv.org/pdf/2106.06400). Its Corollary 1.6 gives log power $2a$ in the tail from a **subcritical** triangle bound of log power $a$. Here we prove a finite-volume differential inequality with cost $D(1+\log D)$ using all diagram orders. The input for (1) is at the parameter of interest, cut off in space. We also give the direct subcritical comparison in §5. The three-colour integral estimate, control at unequal boundary susceptibilities, and a separate spatial pruning argument are the proposed advances. The reverse estimate (2) is a localized use of known hyperscaling ideas, included to close the equivalence.

The only imported probability inequality needed is the classical BK inequality for increasing events in a finite Bernoulli product. It bounds the probability of disjoint edge witnesses by the product of the event probabilities, also for any finite number of events by iteration. See [§2 of the same paper](https://arxiv.org/pdf/2106.06400) for its use with paths. We prove the needed local moment estimate directly, in the spirit of [universal tightness, Theorems 2.2–2.5](https://arxiv.org/pdf/2008.11197). The exploration step has a related truncated-moment version in [Lemma III.2.2](https://arxiv.org/pdf/2508.18809). We use no universality assumption transferring results from other models.

## 2. A finite differential inequality

Let $V$ be a finite vertex set with any subset of the lattice edges within it. For bond density $s$ denote connection probabilities by $T(u,v)$, the cluster at $u$ by $K_u$, and set

$$
 \chi_u=\mathbb E_s|K_u|,\qquad X=|V|^{-1}\sum_u\chi_u,\qquad
 Q=\sum_u\chi_u^2.
$$

For $z\in H\subseteq V$ put
$$
 f_z(H)=\sum_{w\sim z,\ w\notin H}\mathbb E_s |K_w^{V\setminus H}|,\quad
 a_z(H)=1+s f_z(H),\qquad W_z(H)=\sum_{u\in H}T(z,u).
$$
The superscript means the graph after deletion. A missing edge of the original graph never contributes.

For each $u\in H$,
$$
 \chi_u\le\sum_{z\in H}T(u,z)a_z(H). \tag{8}
$$
For targets in $H$ use the 1 in $a_z$. For each target outside $H$ take the last exit $(z,w)$ of a simple open path. Its prefix, the exit edge and its suffix avoiding $H$ have disjoint edge witnesses. Sum BK over exits and targets. This is valid for every deterministic $H$.

Differentiating the product law with respect to $s$ sums the expected changes on forcing each edge open versus closed. For a connected pair event the change is the pivotal indicator. Its expectation times $1-s$ is the probability of a closed pivotal. Given $K_y=H$, edges outside $H$ are fresh, and opening each boundary edge adds just the outside cluster reached through that edge. Consequently
$$
 J:=\sum_y\mathbb E_s\sum_{z\in K_y}a_z(K_y)
 = |V|\,[X+s(1-s)X']. \tag{9}
$$
The identity at endpoints follows by polynomial continuity. Applying (8) throughout $K_y$ and summing over $y$ gives
$$
 Q\le\sum_y\mathbb E_s\sum_{z\in K_y}a_z(K_y)W_z(K_y). \tag{10}
$$
Indeed the left side before simplification is $\sum_{y,u}T(y,u)\chi_u$.

Let $P$ be an even nonnegative finitely supported function on $\mathbb Z^6$ with nonnegative Fourier transform, $P(v-u)\ge T(u,v)$ for $u,v\in V$. Write
$$
 D=(P*P*P)(0)=\int\widehat P(\theta)^3\,d\theta\ge1
$$
with normalized Haar measure on the frequency torus. We will prove
$$
 X+s(1-s)X'\ge c\,\frac{Q/|V|}{D L(D)}
 \ge c\,\frac{X^2}{D L(D)}. \tag{11}
$$

## 3. All orders of the weighted diagram

For every integer $k\ge1$ we claim
$$
 \sum_y\mathbb E_s\sum_{z\in K_y}a_z(K_y)W_z(K_y)^k
 \le 13 Q (2k-1)!!\,D^k. \tag{12}
$$

Re-root the sum at $z$ by $z\in K_y\iff y\in K_z$. Bound $a_z$ by
$h_z=1+\sum_{w\sim z}\chi_w$. On expanding, each term has $k$ marked vertices $u_1,\ldots,u_k$ weighted by $\prod_i T(z,u_i)$ and one unweighted vertex $y$, all required to connect to $z$.

Use a tree with leaf $z$ as root and the $k+1$ other labelled leaves $u_i,y$. All internal vertices have two children. The probability of the connection event is at most the sum over these trees and assignments of their internal vertices of the product of the $T$ factors on tree edges. Indeed take a spanning tree of a witnessing cluster, prune it to the terminals, attach zero-length edges for coincident or internal terminals, suppress unlabelled degree-two vertices, and resolve higher degrees by zero-length edges. Its paths are edge-disjoint, so BK and a union bound apply. The count is $(2k-1)!!$ by inserting a new leaf on any edge of the previous tree, starting with a single edge. The children are unordered.

First sum the $y$ edge exactly, giving $\chi_v$ at its parent $v$. Keep the internal vertex $v$ even though it now has one child. Replace all other factors, including the $k$ extra weights, by $P$ of the displacement. For fixed displacements from $z$ the sum over allowed translations of $h_z\chi_v$ is at most
$$
 \|h\|_2\|\chi\|_2\le13 Q,
$$
by extending by zero, using $\chi_z\ge1$ and the twelve possible neighbour shifts. Now all relative positions may be summed without restriction. In particular there was no assumption that boundary and bulk susceptibilities are comparable.

**Integral lemma.** The remaining spatial sum for each tree is at most $D^k$.

Fix $z=0$. The remaining $2k$ tree edges have freely summable increments. Fourier expand just the $k$ extra weights $P(u_i)$ with frequency variables $\theta_i$. Summing each increment produces $\widehat P$ at the sum of the frequencies of all marked leaves descending from that edge, since the path to a leaf uses precisely its ancestor edges. The removed $y$ contributes no frequency. The result is an integral of $3k$ factors $\widehat P$ with the following multiset of row vectors in $\mathbb Z^k$.

* Each marked leaf supplies two copies of its coordinate vector, one for its incoming edge and one for its extra weight.
* Each internal node supplies the indicator of its descendant marks, including the incoming edge from $z$ at the top node.
* The leaf $y$ has no row.

These rows split into three bases of determinant $\pm1$. Here is a constructive induction, keeping the original $y$ as a formal leaf. In a subtree containing $y$, require three bases on its marks. In a subtree without $y$, require two bases and one colour deficient by one row which becomes a basis on adjoining the indicator of all marks of that subtree. The deficient colour can be prescribed by permuting colours. A marked leaf and $y$ satisfy these rules, using empty bases in dimension zero.

At a node with $y$ in one child the other child is deficient in one colour. Give the new sum row that colour. Subtracting the contribution of the complete child using its integer basis leaves exactly the missing completion. At a node without $y$, choose different deficient colours for the children and complete just one with the new row. The other remains completable by the full subtree sum by the same subtraction. This proves the claim including unimodularity.

Apply Hölder with three exponents 3, grouping factors by colour. Each colour product cubed integrates to $D^k$, since its basis gives a measure-preserving torus change of variables. Nonnegativity of $\widehat P$ allows the use of its third power. All sums involving the tree increments were finite. This proves the lemma and (12).

Finally, Hölder in (10) for the measure weighted by $a_z$ gives for $k\ge2$
$$
 Q\le J^{1-1/k}[13 Q(2k-1)!!D^k]^{1/k},\qquad
 J\ge Q\,13^{-1/(k-1)}(2kD)^{-k/(k-1)}.
$$
For $k=1+\lceil\log(2D)\rceil$ we have $(2D)^{1/(k-1)}\le e$, $k^{1/(k-1)}\le2$ and $k\lesssim L(D)$. This proves (11).

## 4. From a free box to the tail

Take $V=B_{2n}$ with all internal edges, and fix the upper parameter $p\in(0,1)$. A sharp spatial cutoff of a Fourier-positive kernel need not preserve positivity. Use instead $H=B_{8n}$ and
$$
 P(w)=\frac1{|B_{4n}|}\sum_{x,x+w\in H} T_{H,p}(x,x+w).
$$
This function is even and Fourier-positive since the transform is the expected sum over clusters in $H$ of $\big|\sum_{x\in K}\exp(i\theta\cdot x)\big|^2$, divided by $|B_{4n}|$. For $u,v\in V$, $V-u\subseteq B_{4n}$. Every translate $x+(V-u)$ with $x\in B_{4n}$ lies in $H$, giving $P(v-u)\ge T_{V,s}(u,v)$ for $s\le p$. Since $H-x\subseteq B_{16n}$ for $x\in H$, also
$$
 P(w)\le 2^6 t_{p,16n}(w),\qquad D\le 2^{18}D_p(16n).
$$

We record the transfer in a form reusable below. If for $p/2\le s\le p$
$$
 X+s(1-s)X'\ge c X^2/G,\qquad G\ge1, \tag{13}
$$
then $F_p(n)\lesssim_p G\sqrt n$ (the constant also depends on $c$). Indeed $(sX)'=X+sX'\ge c(sX)^2/G$ by monotonicity and $s\le1$. Integrate the derivative of $-1/(sX)$ from $q=p-p/(2\sqrt n)$ to $p$ to get $X(q)\le G/[cq(p-q)]$. For every root in $B_n$, exploration stopping upon finding $n$ vertices, or exhausting the cluster, gives the same truncated size inside $V$ as in full space. All discovered vertices can be joined by a tree of at most $n-1$ edges before stopping. Thus $F_q(n)\le |V|X(q)/|B_n|\le 2^6 X(q)$.

For completeness, take a deterministic exploration order, examining untested edges from the discovered cluster to undiscovered vertices. Let $Z=S\wedge n$ and $N$ be the number of examined edges, so $N\le12Z$. The probability of a stopped transcript is the product of the probabilities of its examined bits. Differentiating this finite sum,
$$
 F_s'(n)=\mathbb E_s[Z\,M], \qquad
 M=\sum_{i=1}^N \frac{\omega_i-s}{s(1-s)},\qquad
 \mathbb E_s M^2=\frac{\mathbb E_s N}{s(1-s)}.
$$
The last identity follows by conditioning before each query, with zero increments after stopping. Cauchy–Schwarz and $Z^2\le n Z$ yield
$$
 (\log F_s(n))'\le\sqrt{12n/[s(1-s)]}.
$$
Integration from $q$ to $p$ costs only a constant factor depending on $p$. This proves the transfer. Apply it to (11) with the kernel above to obtain (1). Even an infinite cluster would be counted correctly by this argument.

## 5. Comparison under a subcritical triangle input

Write $\Delta_s=(\tau_s*\tau_s*\tau_s)(0)$, possibly infinite.
For a fixed $p\in(0,1)$, suppose $\Delta_s\lesssim L(1/(p-s))^a$ as $s\uparrow p$, $a\ge0$. Then
$$
 F_p(n)/\sqrt n\lesssim L(n)^a L(L(n)), \tag{14}
$$
with the last factor removable if $a=0$. In (11) use the construction of §4 at $s_*=p-p/(4\sqrt n)$, so $D\le2^{18}\Delta_{s_*}$. Integrate only from $q$ to $s_*$, an interval of half the previous length, to bound $X(q)$. The stopped transcript comparison still goes all the way to $p$. For $a>0$, (14) improves the log power $2a$ from the subcritical triangle criterion cited in §1. Equation (1) itself requires no subcritical hypothesis.

### Proof of the corollary

First, set $t=r^{-20}$ for large $r$. In a common uniform coupling the probability that any edge in $B_r$ differs at $p$ and $p-t$ is $O(r^6t)$. There are $O(r^{12})$ contributing pairs and changing the three factors of a product in $[0,1]$ costs at most the sum of their changes. Hence
$$
 D_p(r)\le \Delta_{p-t}+O(r^{18}t).
$$
This proves the implication from the subcritical bound to the free one.

Assume now $D_p(r)\lesssim L(r)^a$. Write $H_a(r)=L(r)^a L(L(r))$ for $a>0$ and $H_0(r)=1$. By (1), $\mathbb P_p(S\ge m)\lesssim H_a(m)/\sqrt m$. For $x\in B_r$ and $m=r^{30}$ the error $\tau_p(x)-t_{p,m}(x)$ is at most this tail since any connection lost upon restriction must leave $B_m$. Consequently
$$
 D_p(r)\le\widetilde D_p(r)
 \le D_p(m)+O(r^{12} H_a(m)/\sqrt m).
$$
This proves the comparison with the clipped full-space sum.

It remains to bound the entire subcritical triangle. Put $q=p-t$ and $N=\lceil t^{-2}\rceil$ for small $t>0$. Applying (11) on $B_{2N}$ with the kernel of §4 and integrating from $q$ to $p$ gives $X_{B_{2N}}(q)\lesssim H_a(N)/t$. For each root in $B_N$ the translated box of radius $N$ fits inside $B_{2N}$, so
$$
 B:=\sum_x t_{q,N}(x)\le 2^6 X_{B_{2N}}(q)\lesssim H_a(N)/t=o(N).
$$
Average over integer radii $N/2\le l<N$. For some $l$ the sum of $t_{q,N}$ on the sphere of radius $l$ is at most $3B/N$. Define
$$
 b(x)=t_{q,l}(x),\qquad
 h(w)=q\,\mathbf1_{\{w\notin B_l\}}
 \sum_{v\in B_l:\,v\sim w} b(v).
$$
Here $\|b\|_1\le B$, $\|h\|_1\le36 B/N\le1/2$ for sufficiently small $t$. A simple open path either stays inside $B_l$ or has a first exit. In the latter case use BK for the inside prefix, the exit edge, and the unrestricted suffix. Thus $\tau_q\le b+h*\tau_q$. This application follows also by first bounding connection events in finite boxes and exhausting space.

Iteration using $\|\tau_q\|_\infty\le1$ gives $\tau_q\le\sum_{i\ge0} h^{*i}*b$ with the zeroth convolution power a point mass. In particular $\|\tau_q\|_1\le2B$, which proves the claimed susceptibility bound without presupposing finiteness. Since both kernels are supported in $B_N$, terms with $i<N$ vanish outside $B_{N^2}$. Hence the sum of $\tau_q$ outside that box is at most $2^{1-N}B$.

The triangle terms with at least one displacement outside $B_{N^2}$ cost at most three times this tail sum times $\|\tau_q\|_1$, using the remaining factor at most one. Inside use monotonicity, obtaining
$$
 \Delta_q\le\widetilde D_p(N^2)+O(2^{-N}B^2)
 \lesssim L(1/t)^a .
$$
This proves all implications.

## 6. Local volume and the converse

Here is the elementary local moment bound used twice below. On a finite graph take a nonempty set $E$ of vertices, write $N_y=|K_y\cap E|$, and let
$$
 d_E^2=\sum_{u,v\in E}T(u,v)=\mathbb E\sum_{\text{clusters }K}|K\cap E|^2.
$$
For every root, including roots outside $E$,
$$
 \mathbb E N_y^2\le C_0 d_E\,\mathbb E N_y. \tag{15}
$$

For integer $l\ge1$, $N_y\ge3l$ implies disjoint occurrence of $N_y\ge l$ and $\max_K|K\cap E|\ge l$. To see this, root a spanning tree at $y$ and mark the vertices of $E$. Take a deepest vertex with at least $l$ descendant marks counting itself. Its child subtrees each have fewer than $l$. Include this vertex and add whole child subtrees until reaching $l$ marks. The piece has at most $2l-1$ marks. Removing its edges and the included child subtrees leaves a connected root piece, retaining the chosen vertex, with at least $l$ marks. The pieces can share a vertex and their edge sets are disjoint. Singletons can use empty witnesses. Therefore BK and Markov give
$$
 \mathbb P(N_y\ge3l)\le\mathbb P(N_y\ge l)\,d_E^2/l^2.
$$
Set $m_0=\lceil d_E\rceil\le2d_E$. Below $3m_0$ bound the square by $3m_0 N_y$. In the range $[3^i m_0,3^{i+1}m_0)$, $i\ge1$, the expectation of the square is at most
$(3^{i+1}m_0)^2 d_E^2\,\mathbb E N_y/(3^{i-1}m_0)^3$.
Summing proves (15), for example with $C_0=250$. Exhaustion gives the same inequality in full space for finite $E$, by monotone convergence. This allows connections that leave $E$ and return.

In full space $d_E^2\le m U_p(m)$ for $|E|=m$. Take $h=\lceil 2 C_0\sqrt{m U_p(m)}\rceil$. By (15),
$\mathbb E[N_0;N_0>h]\le\mathbb E N_0/2$, whence
$$
 U_p(m)\le 2 F_p(\min(m,h))
 \le 4 A_p(m)\sqrt h.
$$
Here the supremum need not be attained. Using $U_p(m)\ge1$ and rearranging proves (2).

To see (3), take any restriction of $\tau_p$ to a set of $M$ points, setting the rest equal to zero. Order the points by decreasing value and group ranks $2^i,\ldots,2^{i+1}-1$, truncating the last block. Block $i$ has supremum at most $U_p(2^i)/2^i$. In a triple of blocks $i\le j\le k$, any two displacements determine the third in the triangle sum. Thus at most $2^{i+j}$ terms occur for each of the at most six orderings. By (2) the contribution for each ordering is at most
$$
 C A_p(M)^4\,2^{-(k-i)/3-(k-j)/3}.
$$
Summing two geometric series and then over $k$ proves (3) with $M=|B_r|$, even with all three factors replaced by their full-space values restricted to $B_r$. Under the stated $U_p(m)$ bound one instead obtains $C L(M)^{3b}$ in place of $C A_p(M)^4$. This completes the equivalences. The change from $n$ to a fixed polynomial in $n$ preserves polylogarithmic growth.

## 7. Spatial improvement without the logarithm of the triangle

We prove (5) by a different estimate of (8). Work in $V=B_{2n}$ uniformly at $s\le p$. For a dyadic integer $R\ge1$ put $M_R=R^4 L(R)^{b/2}$. From (4),
$\sum_{B_{cR}}\tau_p\lesssim_{c,K,b} R^2 L(R)^b$
for fixed $c\ge1$, by summing over shells. Partition the lattice into disjoint cubes of side $R$ (in sites). For each cube use as $E$ its enlargement by distance $R$, intersected with $V$. Ignore empty enlargements. Then $d_E\lesssim M_R$ by the preceding shell estimate, and the enlargements have bounded overlap. For any $y\in V$, (15) yields
$$
 \mathbb E_s\sum_{u\in K_y}|K_y\cap(u+B_R)|
 \le\sum_E\mathbb E_s |K_y\cap E|^2
 \lesssim M_R \sum_E\mathbb E_s|K_y\cap E|
 \lesssim M_R\chi_y. \tag{16}
$$
The first inequality groups $u$ by its original cube. No conditioning on the size or the geometry of $K_y$ is used.

For a nonempty set $H\subseteq V$ define
$$
 W^*_u(H)=\sum_{v\in H} g(\|u-v\|),\qquad
 g(t)=K(1+t)^{-4}L(1+t)^b .
$$
Enlarge $K$ if necessary so $g(0)\ge1$. Group distances by the first dyadic radius covering them, including 0 in radius 1. From (16),
$$
 \mathbb E_s\sum_{u\in K_y} W^*_u(K_y)
 \lesssim \chi_y\sum_{R=1,2,4,\ldots,\ R\le 8n}
 R^{-4} L(R)^b M_R
 \lesssim \chi_y L(n)^{1+3b/2}.
$$

Choose $H_0=C L(n)^{1+3b/2}$ with $C$ twice a valid final constant. For each realized set $H$ retain $G(H)=\{u\in H:W^*_u(H)\le H_0\}$. We have $\sum_y\mathbb E_s|G(K_y)|\ge |V|X/2$.
Crucially, for **every** $z\in H$,
$$
 \sum_{u\in G(H)}T(u,z)\le C_b H_0. \tag{17}
$$
Indeed if the retained set is nonempty, take its nearest point $v$ to $z$. For all retained $u$, $\|v-u\|\le 2\|z-u\|$. The bound $g(r)\le C_b g(t)$ holds for $0\le t\le2r$. When $t\ge r$ this costs at most 16, and otherwise use boundedness of $w^{-4}(1+\log w)^b$ for $w=(1+r)/(1+t)\ge1$. Summation gives (17). This comparison uses only the envelope, with no monotonicity assertion about percolation.

Use (8) just for retained $u$ and sum over $H=K_y$ and $y$. By (17) the right hand side is at most $C_b H_0 J$. On the left set $m_u=\sum_y\mathbb P_s(u\in G(K_y))\le\chi_u$. Then
$$
 \sum_u \chi_u m_u\ge\sum_u m_u^2
 \ge |V|^{-1}(\textstyle\sum_u m_u)^2\ge |V| X^2/4.
$$
Thus (13) holds with $G=H_0$ up to constants. This proves (5).

More generally the same proof gives a finite input version. In place of (4) take a positive envelope $g$ of $t_{p,4n}$ on $[0,4n]$ such that $g(r)\le C_*g(t)$ whenever $t\le 2r$ in the interval. In (16) use
$M_R=[(3R)^6\sum_{x\in B_{3R}\cap B_{4n}}t_{p,4n}(x)]^{1/2}$
since $V-u\subseteq B_{4n}$. In the dyadic sum use the maximum of $g$ on the corresponding integer shell, omitting empty shells. The resulting sum bounds $F_p(n)/\sqrt n$ up to constants depending only on $p,C_*$. This statement makes no critical asymptotic assumption.

## 8. Lower windows and the open boundary

Under both hypotheses of Theorem 2, (15) applied to $B_r$ gives
$$
 F_p(n)\gtrsim r^2 L(r)^b\quad\text{if}\quad n\ge C r^4 L(r)^{b/2}.
$$
Indeed $d_{B_r}\lesssim r^4 L(r)^{b/2}$ and at most half the expectation is lost above $2C_0 d_{B_r}$. Take $r$ the integer part of a sufficiently small constant times $n^{1/4} L(n)^{-b/8}$ to get (6). For $m=\lfloor n/L(n)^{d_0}\rfloor$, (5) gives $F_p(m)=o(\sqrt n L(n)^{3b/4})$. Now
$$
 F_p(n)-F_p(m)
 =\sum_{j=m+1}^n\mathbb P_p(S\ge j)
 \le 2\sqrt n\max_{m<j\le n}\sqrt j\,\mathbb P_p(S\ge j).
$$
This proves (7), with no inference from an average to a pointwise lower bound at a prescribed index.

For clarity, if the **pointwise** lower counterpart of (4) holds as well, then $D_p(r)\asymp L(r)^{1+3b}$. The upper bound follows by the block calculation since (4) gives $U_p(m)\lesssim m^{1/3}L(m)^b$ by splitting at radius $m^{1/6}$ and using the same comparison for $g$ as in (17). For the lower bound, $0\le\tau_p(x)-t_{p,r}(x)\le\mathbb P_p(S\ge r)$ for $x\in B_r$. By (5) this error is $O(r^{-1/2}L(r)^{1+3b/2})$, negligible uniformly against the pointwise lower envelope for $\|x\|\le r^{1/10}$. For dyadic $R$ sufficiently large and $4R\le r^{1/10}$ choose $x$ with first coordinate in $[R,3R/2]$ and other coordinates in $[0,R/4]$, and $y$ in the negative of the same region. There are $\gtrsim R^{12}$ pairs, all three distances comparable to $R$, and no duplication across scales. Each scale gives $\gtrsim L(R)^{3b}$ in the free triangle. Sum over scales.

For $b=1/21$ the three powers $1+3b/2$, $3b/4$, $1+3b$ are respectively $15/14$, $1/28$, $8/7$. Neither (4) nor polylogarithmic growth of the free triangle is established here at $p_c$. In particular (7) even under its assumptions leaves gaps between indices. Theorem 1 is unconditional, but it does not decide either side of PC-90709, nor prove any numbered milestone unconditionally. The remaining Milestone 2 question can be posed entirely as growth of finite free triangles. Reaching the proposed $2/7$ law would still require sharper estimates on both sides, even given the expected two-point law.

## 9. Verification scope

The argument above is analytic. The companion program uses exact integer and rational checks on finite instances, including tree decompositions, diagram sums and percolation enumerations. It stress-tests steps that could fail through a multiplicity, boundary, truncation or exponent error. Its success does not verify infinite-volume hypotheses or substitute for the induction and inequalities above.
