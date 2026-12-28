# PC-91214: Hamiltonian routing time versus graph diameter

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Status and results

**The question is not decided here.** This is a partial result. I prove neither a sublinear family nor a uniform bound $T(G)\ge cD(G)$.

Notation: $J=3\pi/4$ is the edge budget, $D$ is the diameter, $\delta$ is the minimum degree, and $c_*=\inf_G T(G)/D(G)$ over all finite connected simple graphs with at least two vertices.

| # | Proved statement |
|---|---|
| 1 | The answer is **yes if and only if $c_*=0$**. If $c_*>0$, then $T(G)\ge c_*D(G)$ for every graph, with no threshold $D_0$. If $\inf_n T(K_n)=0$, the answer is yes. |
| 2 | $T(K_n)\le 4/3$. On every graph a SWAP at distance $d$ takes at most $(d+7)/3$. If $L\mid m$, $m\ge2$, then $T(P_L\square K_m)\le(2L+14)/3$ with $D=L$. Hence $c_*\le 2/3$. |
| 3 | $T(G)\ge 1/(3\sqrt{\delta(G)})$. |
| 4 | An explicit light cone: $T\ge d/(3\pi e^2\Delta)$ when an input moves distance $d$. |
| 5 | Schedules of commuting Clifford pulses need at least $D/3$. For the diametric SWAP the optimum in this class is $D/3+O(1)$ on every graph. |
| 6 | **Twin-symmetry obstruction.** If the controls treat vertices in classes, and each class couples to at most $K$ other classes, then $T\ge d/(3\pi e^2K)$. The vertex degree does not enter. A version stable under small asymmetry also holds. |
| 7 | On $K_{2,M}$ one schedule moves an excitation in time $2\sqrt2/(3\sqrt M)$ when the middle is in $\lvert0\cdots0\rangle$. The same schedule does nothing when the middle is in singlets. |

Consequence of 5 and 6: a sublinear scheme cannot consist of commuting Clifford pulses. It also cannot use blob-uniform controls, however large the blobs are. The number of coupled classes per class must be unbounded.

Conventions. One-site unitaries are free. $T$ is an infimum, so each statement about composed protocols is applied to protocols within $\varepsilon$ of optimal, and then $\varepsilon\to0$. Idle time is allowed. A **CZ round** applies CZ on any set of edges at once. Up to one-site gates, CZ is $e^{-i(\pi/4)Z\otimes Z}$. All these terms commute, so a round takes $(\pi/4)/(3\pi/4)=1/3$, even when edges share vertices.

## 1. Reduction to one infimum

**Lemma 1.** $T(G\square H)\le 2T(G)+T(H)$ and $D(G\square H)=D(G)+D(H)$.

*Proof.* The distance formula is standard. Let $p$ be a permutation of $V(G)\times V(H)$. Make a bipartite multigraph with one edge from $h$ to $h'$ for each token that starts in the copy $G\times\{h\}$ and ends in $G\times\{h'\}$. It is $|V(G)|$-regular. By König's theorem it splits into $|V(G)|$ perfect matchings. Label the matchings by the vertices $g$ of $G$.

1. In every copy of $G$, move each token to the coordinate $g$ of its matching.
2. In every copy $\{g\}\times H$, move each token to its final $h'$. This is a permutation because the tokens form a matching.
3. In every copy of $G$, move each token to its final $G$-coordinate.

Copies use disjoint edges, so each step runs in parallel. $\square$

**Theorem 1.** A sequence with $D(G_j)\to\infty$ and $T(G_j)/D(G_j)\to0$ exists if and only if $c_*=0$. If $c_*>0$, then $T(G)\ge c_*D(G)$ for all $G$.

*Proof.* "Only if" and the last sentence follow from the definition. For "if", choose $G_j$ with $T(G_j)\le D(G_j)/j$. Iterating Lemma 1 for the $k$-fold Cartesian power gives
$$T(G_j^{\square k})\le(2k-1)T(G_j),\qquad D(G_j^{\square k})=kD(G_j).$$
So the ratio is below $2/j$ for every $k$. Take $k\ge j$. $\square$

**Corollary.** If $\inf_nT(K_n)=0$, Hamming graphs $K_n^{\square k}$ give a positive answer. The converse is not claimed. (The problem's source audit already notes that vanishing $T(K_n)$ suffices, by a clique-chain argument.)

So one finite graph with small ratio $\eta$ gives an infinite family with ratio below $2\eta$. The question is about finite systems.

## 2. Upper bounds

A Clifford unitary is fixed up to a one-site Pauli and a phase by its action on Paulis modulo signs. One-site Paulis are free, so signs are ignored. Write a Pauli as $(x,z)\in\mathbb F_2^{n}\oplus\mathbb F_2^{n}$. For a symmetric matrix $S$, CZ on its off-diagonal support, with phase gates on its diagonal, acts by $z\mapsto z+Sx$. Call this $\mathcal L_S$. Conjugating by Hadamards gives $\mathcal U_S:x\mapsto x+Sz$. Each costs one round.

**Theorem 2(a).** $T(K_n)\le4/3$.

*Proof.* Let $P$ be the matrix of $p$. On each cycle $(c_0,\dots,c_{k-1})$ let $R$ be the reflection $c_i\mapsto c_{-i}$. Then $R^2=1$ and $RPR=P^{-1}$. Work over $\mathbb F_2$ and set
$$A=PR,\qquad B=(1+P)R,\qquad C=R,\qquad D=(P^{-1}+1)R .$$
$R$ is symmetric. Also $(PR)^T=RP^{-1}=PR$, and $P^{-1}R$ is symmetric in the same way. So all four matrices are symmetric. We have $A=PC$ and $B=PD$. Further $DC=P^{-1}+1$, so $P(1+DC)=1$, and $1+AB=1+P(1+P^{-1})=P$. Therefore
$$\mathcal U_A\mathcal L_B=\begin{pmatrix}1+AB&A\\B&1\end{pmatrix}
=\begin{pmatrix}P&PC\\PD&P(1+DC)\end{pmatrix}
=\begin{pmatrix}P&0\\0&P\end{pmatrix}\mathcal L_D\,\mathcal U_C .$$
Each $\mathcal L_S,\mathcal U_S$ is its own inverse modulo 2. So $\mathcal U_A\mathcal L_B\mathcal U_C\mathcal L_D=\operatorname{diag}(P,P)$, which is the action of $P_p$. That is four rounds. $\square$

**Lemma 2(b) (known: Raussendorf 2005; Bapat et al. 2021).** On a $k$-site path, $k+1$ repetitions of (CZ on all path edges, then H on all sites) reverse the path. The time is $(k+1)/3$.

*Proof.* Let $W$ be one repetition and let $a_i(t)$ be the class modulo signs of $W^tZ_iW^{-t}$. Put $a_0=a_{k+1}=0$. Since $WZ_iW^{-1}=X_i$ and $WX_iW^{-1}=\pm Z_iX_{i-1}X_{i+1}$,
$$a_i(t+1)+a_i(t-1)=a_{i-1}(t)+a_{i+1}(t).$$
From $a_0=0$, induction on $i$ gives $a_i(t)=\sum_{j=0}^{i-1}a_1(t-i+1+2j)$, also for $i=k+1$. The sums for $a_i(t+k+1)$ and $a_{k+1-i}(t)$ are over adjacent blocks. Together they form the sum for $a_{k+1}(t+i)=0$. So $a_i(t+k+1)=a_{k+1-i}(t)$. Times $t=0,1$ give $Z_i\mapsto Z_{k+1-i}$ and $X_i\mapsto X_{k+1-i}$. $\square$

**Theorem 2(c).** For $d_G(v,w)=d\ge1$, the transposition $(v\,w)$ with all other qubits restored takes at most $(d+7)/3$.

*Proof.* Take a shortest path. Cut it into two halves with at most $(d+2)/2$ sites each. Reverse both halves. This puts the two end qubits next to each other. SWAP them in three rounds. Reverse both halves again. All interior qubits return. The count is at most $2\left(\frac{d+2}2+1\right)+3=d+7$ rounds. $\square$

**Theorem 2(d).** Let $L\ge2$, $m\ge2$ and $L\mid m$. Then $T(P_L\square K_m)\le(2L+14)/3$. The diameter is $L$. Hence $c_*\le2/3$.

*Proof.* Call the $K_m$ copies columns $x\in\{0,\dots,L-1\}$ and the paths rows $r$. The reflection $x\mapsto c-x\pmod L$ is a reversal of the interval $[0,c]$ together with a reversal of $[c+1,L-1]$. By 2(b) it takes at most $L+1$ rounds. In each **row step**, row $r$ applies the reflection with $c\equiv r\pmod L$.

Split the token multigraph (start column to end column) into $m$ perfect matchings. Give $m/L$ matchings to each intermediate column $z$. Then exactly $m/L$ tokens go from $x$ to $z$ for each pair $(x,z)$, and exactly $m/L$ go from $z$ to $y$ for each $(z,y)$. In every column there are exactly $m/L$ rows with each residue $c$. So a column permutation can put the tokens $x\to z$ in rows with $c\equiv x+z$, and one row step delivers them. A second column permutation and row step deliver $z\to y$. A third column permutation fixes the row. The total is $3\cdot4+2(L+1)=2L+14$ rounds. Let $L\to\infty$ with $m=L$. $\square$

The clique chain in the problem contains $P_L\square K_m$. So the same bound $(2L+14)/3$ holds there for $L$ cliques of size $m$ with $L\mid m$; its diameter is $L-1$.

## 3. A lower bound from leaving a vertex

**Theorem 3.** If $p(v)\ne v$, then $T(G,p)\ge\dfrac1{3\sqrt{\deg v}}$. Hence $T(G)\ge\dfrac1{3\sqrt{\delta(G)}}$.

*Proof.* Use the normalized Frobenius norm. Let $A(t)=U(t)X_vU(t)^\dagger$ and let $E$ project onto operators $\sigma\otimes1$ with $\sigma$ traceless on $v$. Let $B=EA$ and $f=\|B\|_2$. Then $f(0)=1$. At the end $A=X_{p(v)}$, so $f(T)=0$.

One-site terms preserve the range of $E$ and do not change $f$. For the rest,
$$ff'=\operatorname{Re}\langle B,-i[H,A]\rangle=\operatorname{Re}\langle i[H,B],A\rangle .$$
Only edges at $v$ contribute to $[H,B]$. Each $K_e$ has zero partial traces. So $[K_{vu},B]$ is traceless on $u$. These operators are orthogonal for different $u$, and orthogonal to the range of $E$. Each has norm at most $2Jf$. Hence $\|[H,B]\|_2\le2J\sqrt{\deg v}\,f$, and it only pairs with $(1-E)A$, whose norm is $\sqrt{1-f^2}$. So $|f'|\le2J\sqrt{\deg v}\sqrt{1-f^2}$ almost everywhere where $f>0$. Thus $\arccos f$ grows at rate at most $2J\sqrt{\deg v}$. It must reach $\pi/2$, so $T\ge(\pi/2)/(2J\sqrt{\deg v})=1/(3\sqrt{\deg v})$. $\square$

In the clique chain $\delta=2m-1$, so $T\ge1/(3\sqrt{2m-1})$. For $m\gg D^2$ this exceeds the order of $D/\Delta$ and of $1/h$. It still tends to zero as $m\to\infty$.

## 4. Explicit light cone

**Lemma 4.** Let the maximum degree of active couplings be $\Delta$, let $d(v,w)=d\ge1$, and let $T\le d/(3\pi e^2\Delta)$. Then $\|[U X_vU^\dagger,Z_w]\|\le 2\sum_{k\ge d}\frac{(3\pi\Delta T)^k}{k!}<\frac65$. If instead $w$ is not connected to $v$ by active couplings, the commutator is zero.

*Proof.* For a vertex or edge $S$ let $C_S(s)$ be the supremum of $\|[U(T,s)OU(T,s)^\dagger,Z_w]\|$ over $\|O\|\le1$ supported on $S$. Differentiate in $s$. Only edges meeting $S$ contribute. Write hats for conjugation by $U(T,s)$. The Jacobi identity gives $[[\hat K,\hat O],Z_w]=[\hat K,[\hat O,Z_w]]+[[\hat K,Z_w],\hat O]$. The first term only rotates $[\hat O,Z_w]$ and preserves its norm. The second has norm at most $2J\,C_e(s)$. So
$$C_S(s)\le C_S(T)+2J\sum_{e\cap S\ne\varnothing}\int_s^TC_e(s')\,ds' .$$
Iterate. A nonzero term needs a chain of $k\ge d$ edges from $v$ to $w$. There are at most $\Delta(2\Delta-1)^{k-1}\le(2\Delta)^k$ chains. Each end value is at most 2. This gives the series, since $4J\Delta=3\pi\Delta$. With $x=3\pi\Delta T\le d/e^2$ and $k!\ge(k/e)^k$, each term is at most $e^{-k}$. The sum is at most $1/(e-1)<3/5$. $\square$

If $p(v)=w$, the commutator is $[X_w,Z_w]$, with norm 2. So $T>d/(3\pi e^2\Delta)$. This is the known $\Omega(D/\Delta)$ bound with a constant.

## 5. Commuting Clifford pulses are linear in the diameter

A **commuting Clifford pulse** has $H(t)=\sum_Pa_P(t)P$. The $P$ are commuting weight-two Paulis on edges, in local axes fixed during the pulse. The pulse unitary is Clifford in those axes. Arbitrary one-site unitaries are allowed between pulses. All CZ rounds, and all protocols of Section 2, are of this type.

**Theorem 5.** Any such schedule that moves an input a distance $d$ takes at least $d/3$. With Theorem 2(c), the optimum in this class for a diametric SWAP lies in $[D/3,(D+7)/3]$ on **every** graph.

*Proof.* Let $\theta_P=\int a_P$, so the pulse is $\prod_Pe^{-i\theta_PP}$. Let $Q$ be a one-site Pauli at $i$ and let $S_Q$ be the set of $P$ that anticommute with $Q$. Conjugation of $Q$ gives $\prod_{P\in S_Q}(\cos2\theta_P-i\sin2\theta_PP)\,Q$.

*All products of subsets of $S_Q$ are different Paulis, up to phase.* Every $P\in S_Q$ contains $i$. Look at the other endpoint $j$. For one edge $ij$, two different commuting terms $\sigma_a\sigma_b,\sigma_{a'}\sigma_{b'}$ have $b\ne b'$. (If $b=b'$, commuting forces $a=a'$.) Three different commuting terms on one edge multiply to a scalar, so an even number of them anticommute with $Q$. Hence $S_Q$ has at most two terms on each edge, and their labels at $j$ are independent. Different edges have different $j$. So the labels at the outer endpoints determine the subset.

The squared Pauli coefficients are therefore a product distribution with factors $(\cos^22\theta_P,\sin^22\theta_P)$. The image is a single Pauli, so each factor is a point mass. Thus $\theta_P\in(\pi/4)\mathbb Z$. Every $P$ lies in some $S_Q$, so this holds for all $P$.

If all $\theta_P\in(\pi/2)\mathbb Z$, the pulse is a product of one-site Paulis and moves nothing. Otherwise some $|\theta_P|\ge\pi/4$. Since $|a_P|=|\operatorname{tr}(K_eP)|/4\le J$, that pulse lasts at least $(\pi/4)/J=1/3$. The terms commute, so one pulse enlarges the support of any operator by at most one graph step. At least $d$ such pulses are needed. $\square$

So gains beyond $D/3$ need pulses that are not of this type. Large degree alone does not help this class.

## 6. Twin symmetry removes the gain from large degree

Let $\mathcal C$ be a partition of $V$. A schedule is **class-uniform** if, at every time, exchanging two vertices of one class leaves $H(t)$ unchanged. One fixed local change of axes per vertex may be made first. So for different classes $C,C'$ all pairs $i\in C,\ j\in C'$ carry the same coupling $\sum k^{\alpha\beta}_{CC'}\sigma^\alpha_i\sigma^\beta_j$. Inside a class all pairs carry the same coupling $\kappa_C^{\alpha\beta}\sigma_i^\alpha\sigma_j^\beta$, with $\kappa_C$ symmetric.

The **odd quotient** has one qubit for each class of odd size. Its couplings are $k_{CC'}$. Classes of even size are deleted. Let $K$ be the maximum number of odd classes that couple, at any time, to one odd class.

**Lemma 6.** There is an isometry $\iota$ from the odd-quotient qubits into $(\mathbb C^2)^{\otimes V}$ with
$$H(t)\,\iota=\iota\,(\bar H(t)+c(t)),\qquad c(t)\in\mathbb R,$$
where $\bar H$ has the couplings $k_{CC'}$ and obeys the same edge bound $J$.

*Proof.* In an odd class put the quotient qubit on one vertex and pair the rest into singlets. In an even class pair all vertices into singlets. A singlet is annihilated by $\sigma_1^\alpha+\sigma_2^\alpha$. So $S_C^\alpha=\sum_{i\in C}\sigma_i^\alpha$ satisfies $S^\alpha_C\iota=\iota\sigma^\alpha_C$ for odd $C$ and $S^\alpha_C\iota=0$ for even $C$. The coupling between two classes is $\sum k^{\alpha\beta}S_C^\alpha S_{C'}^\beta$. It becomes $\sum k^{\alpha\beta}\sigma_C^\alpha\sigma_{C'}^\beta$, or zero. Since $\kappa_C$ is symmetric, the coupling inside a class is $\frac12\sum\kappa^{\alpha\beta}S^\alpha S^\beta-\frac12|C|\operatorname{tr}\kappa$. On the range of $\iota$ this is the scalar $\frac12(1-|C|)\operatorname{tr}\kappa$ for odd $C$, and $-\frac12|C|\operatorname{tr}\kappa$ for even $C$. $\square$

**Theorem 6.**
(a) Let a class-uniform schedule realize $P_p$ exactly, and let $d=d_G(v,p(v))\ge3$. Then $v$ and $p(v)$ are connected in the odd quotient, and
$$T\ge\frac{d}{3\pi e^2K}.$$
(b) Let any schedule with edge terms $K_e(t)$ realize $P_p$ with $p(v)=w$ and $d_G(v,w)=d\ge1$. Let $\bar K_e(t)$ be any admissible class-uniform schedule in which $\{v\}$ and $\{w\}$ are classes. Let $K\ge1$ be its quotient degree bound. Then
$$T>\frac{d}{3\pi e^2K}\quad\text{or}\quad\int_0^T\sum_e\|K_e(t)-\bar K_e(t)\|\,dt\ge\frac15 .$$

*Proof.* (a) *First, $\{v\}$ and $\{w\}$ are classes, where $w=p(v)$.* $U=e^{i\phi}P_p$ commutes with all permutations inside classes, so $p$ does too. (If local axes were changed first, this holds up to one-site unitaries. These do not affect the permutation part. Below, read $X,Z$ at $v,w$ in the changed axes, with $U$ including the resulting one-site factors.) If $v$ is in a class with three or more vertices, then $p$ fixes that class pointwise, a contradiction. If the class is $\{v,v'\}$, then $w=v'$. Since $d\ge3$, $v$ and $v'$ are not adjacent and have no common neighbor. But an active coupling $vu$ forces an active coupling $v'u$. So $v$ is uncoupled and cannot move, a contradiction. Use $p^{-1}$ for $w$.

*Second, distances do not shrink.* Take a shortest path of active couplings between classes in the quotient, from $\{v\}$ to $\{w\}$. A coupling between two classes is active on all vertex pairs. So the path lifts to a path in $G$, and the quotient distance is at least $d$.

By Lemma 6, $U\iota=e^{i\phi'}\iota\bar U$. Also $X_v\iota=\iota X_v$ and likewise for $X_w,Z_w$, because $v,w$ are single-vertex classes. Hence $\bar UX_v\bar U^\dagger=X_w$. Apply Lemma 4 to the quotient, whose maximum degree is $K$. ($K\ge1$, or else $v$ could not move.)

(b) Let $\bar U$ now be the evolution under $\bar K$ on all of $V$, and let $\eta$ be the integral. Duhamel's formula gives $\|U-\bar U\|\le\eta$. So $\|\bar UX_v\bar U^\dagger-X_w\|\le2\eta$. The operator $[X_w,Z_w]$ is twice a unitary. Hence $\|[\bar UX_v\bar U^\dagger,Z_w]\psi\|\ge2-4\eta$ for **every** unit $\psi$, in particular for $\psi$ in the range of $\iota$. If $T\le d/(3\pi e^2K)$, Lemma 4 on the quotient gives an upper bound $6/5$ there. So $\eta\ge1/5$. $\square$

**Corollary for the clique chain.** Suppose each clique is divided into at most $q$ classes. A class then couples to fewer than $3q$ others, so $T\ge d/(9\pi e^2q)$. This holds for every clique size $m$. In particular, uniform blob-to-blob driving with special end qubits is never sublinear. A sublinear family needs $q\to\infty$, at least as fast as a constant times $D/T$.

## 7. Initialized and unknown intermediate qubits differ

**Proposition 7.** Let $G=K_{2,M}$ with end vertices $a,b$. Let $K_e=\frac{3\pi}8(XX+YY)$ on every edge. Its norm is $J$. With the middle and $b$ in $\lvert0\rangle$, time $T=\frac{2\sqrt2}{3\sqrt M}$ sends $\alpha\lvert0\rangle_a+\beta\lvert1\rangle_a$ to $\alpha\lvert0\rangle_b-\beta\lvert1\rangle_b$. For even $M$, with the middle in a product of singlets, the same $H$ gives zero, so nothing moves at any time.

*Proof.* With one excitation, $H=JA$, where $A$ is the adjacency matrix. It satisfies $A^3=2MA$. So
$$e^{-iTJA}=1-\tfrac{i\sin(\sqrt{2M}JT)}{\sqrt{2M}}A+\tfrac{\cos(\sqrt{2M}JT)-1}{2M}A^2 .$$
At $\sqrt{2M}JT=\pi$ this is $1-A^2/M$. Since $A^2e_a=M(e_a+e_b)$, it sends $e_a$ to $-e_b$. The second claim holds because $\sum_j\sigma_j^\alpha$ annihilates the singlets. $\square$

Theorem 3 gives $1/(3\sqrt M)$ for leaving $a$. So its order $M^{-1/2}$ is attained for this restricted input. This is not an exact routing protocol, because the middle qubits hold unknown data in the problem.

## 8. What remains open

- Whether $c_*=0$. Proved here: $0\le c_*\le2/3$. No positive lower bound on $c_*$ is claimed.
- Whether $T(K_n)\to0$. Proved here: $\frac1{3\sqrt{n-1}}\le T(K_n)\le\frac43$ for $n\ge2$.
- Whether any exact protocol, on any graph, has $T(G)/D(G)<1/3$.

A positive answer must use unboundedly many control classes and must not be a schedule of commuting Clifford pulses. It must also act correctly on all intermediate states, including singlets. A negative answer must cover class-rich, non-Clifford controls. Those are not touched by Theorems 5 and 6.

## 9. Relation to earlier work

- Bapat, Childs, Gorshkov, Schoute, [PRX Quantum 4, 010313 (2023)](https://doi.org/10.1103/PRXQuantum.4.010313): source of the question and of the bounds $\Omega(D/\Delta)$ and $\Omega(1/h)$. Lemma 4 is their first bound with an explicit constant.
- Raussendorf, [PRA 72, 052301 (2005)](https://doi.org/10.1103/PhysRevA.72.052301), and Bapat et al., [Quantum 5, 533 (2021)](https://doi.org/10.22331/q-2021-08-31-533): fast reversal. The second paper also gives path routing in $(1-\varepsilon)n$, about $2n/3$ on average, and $n/3+O(k^2)$ when $k$ qubits move. So the leading term in Theorem 2(c) is known on paths. Theorem 2(d) is a worst-case $2/3$ ratio, but on a different graph family.
- Constant-round Clifford circuits with all-to-all gates are known, for example [arXiv:2510.13761](https://arxiv.org/abs/2510.13761). I do not claim priority for Theorem 2(a).
- Devulapalli et al., [PRX Quantum 7, 010310 (2026)](https://doi.org/10.1103/7b1x-hjcy), treat vertex bottlenecks. According to the problem's source audit, a square-root lower bound for the star was already submitted to Physics Commons (issue 5235). Theorem 3 is of the same general kind. I have not compared the proofs, and I claim no priority for it.
- Yin, [arXiv:2509.25345](https://arxiv.org/abs/2509.25345): fast gates with initialized ancillas. Section 7 shows in a small example why initialization matters.

I found no published answer to the question in the searches made on 28 December 2026. That search was not exhaustive. I did not find Theorem 6 in the sources checked, but I make no firm novelty claim.

## 10. Verification

`python3 verify_all.py` uses integers and rationals only, in one thread. It checks:

- the four-round circuit for all permutations with $n\le6$ and two large cases, with full amplitudes for $n\le3$;
- reversals and far SWAPs, and the complete protocol of Theorem 2(d) on sampled permutations up to 64 qubits, including edge membership and round counts;
- the constants and orthogonality used in Theorem 3 and Lemma 4;
- the leaf-independence step of Theorem 5 for every commuting set on one edge;
- Lemma 6 on seven class patterns with random integer couplings;
- both parts of Proposition 7.

Negative controls: an extra CZ, one reversal round too few, a $\pi/8$ pulse, a non-uniform coupling and a non-symmetric in-class coupling are all rejected. The finite checks support the proofs. The asymptotic statements rest on the written arguments.
