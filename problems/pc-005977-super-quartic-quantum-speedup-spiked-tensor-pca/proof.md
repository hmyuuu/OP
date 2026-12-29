# How many eigenvalues lie near the top of a real Gaussian Kikuchi matrix?

**PC-5977 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and significance

Let $g_A$ be independent real standard Gaussians on four-element subsets of $[n]$. On the $D=\binom n\ell$ subsets of size $\ell$, define

$$
 M=\binom\ell2,\qquad B=\binom{n-\ell}2,\qquad d=MB,\qquad
 Y_{UV}=\frac{\mathbf1_{|U\triangle V|=4}}{\sqrt d} g_{U\triangle V},
$$

with zero understood off the indicated support. In particular **all** splittings of a four-set use the same real variable. Write $\mathrm{tr}=D^{-1}\mathrm{Tr}$, $L=\lambda_{\max}(Y)$, $F(t)=\mathrm{tr}\,\mathbf1_{[t,\infty)}(Y)$. All decimals denote exact rationals, and unmarked logarithms are natural. We take $\ell\to\infty$, $\ell=o(n)$ without an iterated limit.

**Theorem 1.** The following events hold jointly with probability at least $1-\exp(-\Omega(n^2/\ell))$ for all sufficiently large $n$.

$$
 \|Y\|\le 1.167\sqrt\ell,\qquad
 F(0.853\sqrt\ell)\ge 2^{-200010\ell}.
 \tag{1}
$$

In fact $\limsup \mathbb E\|Y\|/\sqrt\ell\le\sqrt{1.36}$. For each fixed $0<a<1$,

$$
 \mathbb E F(aL)\le e^{-0.85^2a^2\ell/2}+e^{-\Omega(n^2/\ell)}.
 \tag{2}
$$

For $0<a\le0.73$, $F(aL)\ge 2^{-200010\ell}$ on (1). This lower bound holds also for a cutoff $a\|Y\|$, or for $a$ times the deterministic upper benchmark $1.167\sqrt\ell$. The strict-cutoff versions follow from slack in the constants. The same conclusions hold for counting absolute eigenvalues above a fraction of the operator norm, with a factor of two on the exponential tail term in (2) by sign symmetry. Thus at $\ell=\lfloor\log_2 n\rfloor$,

$$
 \mathbb E F(aL)\le O(n^{-0.52a^2})\qquad (0<a<1),
 \qquad
 \mathbb E F(aL)=n^{-\Theta_a(1)}\qquad (0<a\le0.73).
 \tag{3}
$$

The exponent in the lower bound is deliberately loose. The important scale is $e^{-O(\ell)}$ versus $D^{-c}$ for fixed $c>0$, since $\log D\ge\ell\log(n/\ell)$. The upper bound answers the publicly described scoped milestone. The lower bound places $1/\sqrt2$ strictly inside a range where a dimension-power upper bound on the null fraction is false. Section 7 proves a corresponding false-positive result for a specified amplified test. No general quantum lower bound or super-quartic algorithm follows.

### Relation to prior results

The level dependence of the norm up to constants is known from [arXiv:2510.03061, Theorem 1.2](https://arxiv.org/pdf/2510.03061). [arXiv:2610.02008, Sections 1, 3–5](https://arxiv.org/pdf/2610.02008) identifies the disjointness-based limit for fixed parameters, gives an order bound for growing levels and proves a norm convergence theorem for a directed model. We use the trace monoid from that work. We need quantitative mass at growing levels and explicit constants for the **ordinary** model. Our upper estimate uses a creation operator on multisets of four-sets. We bound the extra terms due to non-reversed splittings by counting exposed vertices, then use a second weighted estimate on the same extremizing vector. For the lower estimate we tilt a vector by the number of removable letters and give a uniform operator-to-moment comparison. This avoids assuming norm convergence for the real model.

The benchmark for the application comes from [arXiv:2602.10366, equations (6)–(9), Lemma 3 and Section VII](https://arxiv.org/pdf/2602.10366). Its bosonic conventions differ from the subset model here. All conclusions below concern the subset matrix just defined. The [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005977/) requests a comparison to the best proved classical spectral runtime, including access and preparation. That comparison remains open.

## 2. Gaussian multiplication as a weighted graph

Fix a starting set $U_0$. For a multiset $P$ of four-sets, write $m=|P|$, $m_A$ for its multiplicities, and
$$
 U(P)=U_0\triangle\mathop{\triangle}_{A\in P} A,
 \qquad R(P)=U_0\cup\bigcup_{A\in P} A .
$$
Keep all $P$ with $|U(P)|=\ell$, whether reachable or not. A creation appends $A$ with $|A\cap U(P)|=2$. Write $T=A\cap U(P)$ for the tail and $H=A\setminus T$ for the head. The new current set replaces $T$ by $H$. For brevity $P+A$ and $P-E$ mean adding or deleting a single occurrence. Give the step weight $\sqrt{m_A+1}/\sqrt d$ and its reverse the same weight. Denote the upward operator from degree $m$ by $C_m$.

In the orthonormal Gaussian polynomial basis indexed by $P$, multiplication by $g_A$ raises the $A$-degree with coefficient $\sqrt{m_A+1}$ or lowers it with coefficient $\sqrt{m_A}$. This follows by expanding $\exp(tx-t^2/2)$ in $t$ and using the Gaussian moment generating function for orthogonality. Starting at $(U_0,\varnothing)$, the current set is necessarily $U(P)$ after every multiplication. Hence for every integer $k\ge1$, the expected diagonal of $Y^{2k}$ at $U_0$ is the weight of length-$2k$ returns to the empty multiset. Such paths never exceed degree $k$. On truncating to degrees $0,\ldots,k$, the upward operator has norm $\max_{m<k}\|C_m\|$ by orthogonality of grades. Adding its adjoint gives
$$
 \mathbb E\,\mathrm{tr}\,Y^{2k}
 \le (2\max_{m<k}\|C_m\|)^{2k}.
 \tag{4}
$$
The bound is uniform by permutation symmetry.

Write $C_m=J_m+E_m$, with $J_m$ consisting of steps with $H\cap R(P)=\varnothing$ (fresh steps). Their weights are $1/\sqrt d$. At a parent $P$ there are at most $M\cdot4m(n-\ell)$ nonfresh steps since $|R(P)\setminus U(P)|\le4m$. At a child the sum of the multiplicities of possible deletions is at most $m+1$. Applying Cauchy–Schwarz to the edge sum, putting the square root of the multiplicity on the child vector, gives
$$
 \|E_m\|^2\le 4m(n-\ell)(m+1)/B.
 \tag{5}
$$

Here and below a multiset edge means a four-set occurrence, with degrees counting multiplicity. A **leaf** is a vertex outside $U_0$ in precisely one occurrence of an edge of $P$. It is in $U(P)$ by parity. Call an edge removable if it meets $U(P)$ in exactly two vertices and both are leaves. This is exactly the condition to reverse a fresh step. In particular it has multiplicity one. Each leaf belongs to only one edge. We use three statistics on $P$.

* $x$ is twice the number of removable edges divided by $\ell$.
* $y$ is $1/\ell$ times the following count. For each edge meeting $U(P)$ in three vertices, count the choices of **one** of these three whose exclusion leaves two leaves.
* $z$ is the number of edges having exactly one leaf divided by $\ell$.

An edge counted by $y$ contributes three choices if all three are leaves, one if two are leaves and zero otherwise. Charging each class against the leaves on its edges gives
$$
 x,y,z\ge0,\qquad x+y+z\le1.
 \tag{6}
$$
For a real nonnegative unit vector $f$ on degree $m$ denote averaging with weights $f(P)^2$ by $\langle\cdot\rangle_f$. Put $J_{-1}=0$. The elementary edge bound is $\|J_{m-1}^* f\|^2\le\ell\langle x\rangle_f/2$, using at most $d$ children per parent. In particular all $\|J_m\|^2\le\ell/2$.

## 3. Two estimates for fresh steps

### 3.1. Creating and then deleting

For $\ell\ge4$ put $q=\binom{\ell-2}2/M$. We prove uniformly in the grade that
$$
 \|J_m f\|^2
 \le 1+q\|J_{m-1}^*f\|^2+2\langle y\rangle_f+O(1/\ell).
 \tag{7}
$$

Expand $J_m^*J_m$ as paths $P\to P+A\to P+A-E$. Deleting $A$ contributes at most the identity. Otherwise $E$ is old and disjoint from the new head. First consider $T\cap E=\varnothing$. Then $E$ was removable at $P$, and we may delete $E$ first and create $A$ afterwards. At the common parent $Q=P-E$, the tails for creating $E$ and $A$ are disjoint. This map of paths is injective since the two labeled creations recover the original operations. Summing over all such pairs of creations may include extra paths, which is harmless for $f\ge0$.

At each $Q$ put $b_T=d^{-1/2}\sum_H f(Q+(T\cup H))$, summing over fresh heads. These paths contribute at most $\sum_Q b^t K b$ with $K_{TT'}=\mathbf1_{T\cap T'=\varnothing}$ on pairs of $U(Q)$. On constants $K$ has eigenvalue $qM$ and on their orthogonal complement it is bounded above by $I$. Indeed $K=\mathbf1\mathbf1^t-NN^t+I$ with $N$ the pair-vertex incidence matrix. Thus
$$
 \sum_Q b^t K b\le q\|J_{m-1}^*f\|^2+\sum_Q\sum_T b_T^2,
 \qquad \sum_Q\sum_T b_T^2\le\frac{\ell}{2M}.
$$
The latter uses at most $B$ heads per tail and at most $\ell/2$ removable edges per child.

It remains to count intersecting tails. The two vertices of $E$ present after creating $A$ must already have been leaves of $E$ before that creation. If $|T\cap E|=1$, then $E$ previously met the current set in three vertices. There are $\ell y$ choices of edge and excluded vertex, then at most $\ell$ choices for the other tail vertex. For intersection size two, $E$ previously had four present vertices and at least two leaves, giving at most $\ell/2$ edges and six choices per edge. There are at most $B$ heads per choice. This portion of the path matrix is symmetric since the intersection size equals $|A\cap E|$ in either direction (the reverse creation is fresh as well). Therefore its quadratic form is bounded by the average row sum, using $2f(P)f(P')\le f(P)^2+f(P')^2$. The row sum bound at $P$ is
$$
 (\ell^2 y+3\ell)/M=2y+O(1/\ell).
$$
This proves (7), including splittings that change orientation.

### 3.2. A weighted bound on deletion

Set $w=89/100$, $c=\tfrac32(w^{-2}-1)$. We claim
$$
 \frac{\|J_{m-1}^*f\|^2}{\ell}
 \le \left\langle (1-(1-w)x)^2(x/2+c z)\right\rangle_f+O(1/\ell).
 \tag{8}
$$
For a parent $Q$, let $h(Q)$ be the fraction of the current vertices which are leaves of edges having exactly two leaves. Include edges with additional present nonleaves. In particular $h\ge x$. Define $b(Q)=(1-(1-w)h(Q))^2$. For a fresh creation $Q\to P$, let $j$ count the two-leaf edges of $Q$ hit in exactly one of their leaves by the tail. Thus $0\le j\le2$. Give this transition the auxiliary weight $v=w^j/b(Q)$.

Over two independent uniform vertices with replacement, the expected product of the factors $w$ on marked leaves and $1$ elsewhere is $b(Q)$. Sampling without replacement changes it by $O(1/\ell)$. The case of hitting both leaves of one two-leaf edge has probability at most $\ell/(2M)$ and changes the product by at most one. Consequently $d^{-1}\sum_{P:Q\to P}v\le 1+O(1/\ell)$, since $b(Q)\ge w^2$. Weighted Cauchy–Schwarz gives
$$
 \|J_{m-1}^*f\|^2\le(1+O(1/\ell))
 \sum_P f(P)^2\sum_{Q:Q\to P} v^{-1}.
$$
For each such transition $h$ changes by at most $6/\ell$. Only the newly created edge and at most two old edges losing a leaf can change the marked count. Hence $b(Q)\le (1-(1-w)x(P))^2+O(1/\ell)$.

For a fixed child $P$, each unit counted by $j$ corresponds to a now one-leaf edge $E$ and a vertex of $E$ which ceased being a leaf when the new edge was appended. This vertex is outside $U_0$ and has degree exactly two in $P$, so the other incident edge uniquely identifies the creation to undo. There are at most three such vertices per one-leaf edge. Thus $\sum_{Q:Q\to P}j\le3\ell z(P)$. The chord inequality $w^{-j}\le 1+(w^{-2}-1)j/2$ on $[0,2]$ proves (8).

### 3.3. Closing the estimate

Let $R=\max_{m<k}\|J_m\|^2$ and choose an attaining grade and nonnegative unit right singular vector $f$, possible by entrywise nonnegativity. From (7) and $\|J_{m-1}^* f\|^2\le R$,
$$
 (1-q)R\le1+2\langle y\rangle_f+O(1/\ell),
 \qquad R\le\|J_{m-1}^* f\|^2+O(1).
$$
As $1-q=4/\ell+O(1/\ell^2)$, combining these bounds with weights $2/5,3/5$ respectively and using (8) gives
$$
 R/\ell\le \left\langle
 \frac25(1/4+y/2)+\frac35(1-0.11x)^2(x/2+c z)
 \right\rangle_f+O(1/\ell)\le 0.34+O(1/\ell).
 \tag{9}
$$
Here is a short rational certificate for the last inequality. At each $x$ take $(y,z)=(0,1-x)$ or $(1-x,0)$ by linearity and positivity. For either resulting cubic $p$ on $[0,1]$, $p''\le0$ (check both endpoints of the affine second derivative). The tangent at $9/16$ for the first cubic and at $13/16$ for the second has both endpoint values below $17/50$. For direct verification the endpoint values are as follows, with $T$ the indicated tangent.

| $(y,z)$ | $p''(0)$ | $p''(1)$ | $T(0)$ | $T(1)$ |
| --- | ---: | ---: | ---: | ---: |
| $(0,1-x)$ | $-8850369/396050000$ | $-78837/4450000$ | $137678191811/405555200000$ | $137667636779/405555200000$ |
| $(1-x,0)$ | $-33/250$ | $-5511/50000$ | $69565689/204800000$ | $69553217/204800000$ |

The verifier computes the derivatives and tangents from the polynomials.

Combining (4), (5) and (9), whenever $k=o(\sqrt{n\ell})$,
$$
 (\mathbb E\,\mathrm{tr}\,Y^{2k})^{1/(2k)}
 \le (\sqrt{1.36}+o(1))\sqrt\ell.
 \tag{10}
$$
Since $\log D\le\ell\log(en/\ell)=o(\sqrt{n\ell})$, we may take $\log D\ll k\ll\sqrt{n\ell}$ with both ratios tending to zero in the indicated order, for instance $k=\lceil\sqrt{(\log D)\sqrt{n\ell}}\rceil$. The factor $D^{1/(2k)}$ converting (10) into a bound on $\mathbb E\|Y\|$ tends to one.

## 4. An explicit lower bound for the disjointness operator

Let the alphabet consist of all $M$ pairs of slots from $[\ell]$. Words are identified under swaps of consecutive disjoint letters. Call a word class a heap. Equivalently, order occurrences by imposing precedence on earlier versus later intersecting letters and taking transitive closure. The linear extensions give exactly the representatives, since an available minimal occurrence can be moved left across disjoint letters. The subsequences on each slot determine the heap, by identifying the $j$-th occurrence of each pair consistently in its two subsequences. This also proves cancellation. In particular a prefix in a factorization $h=uv$ corresponds to an order ideal, and is specified by the number of occurrences taken from each slot. Minimal letters, called tips, are pairwise disjoint.

On the Hilbert space with orthonormal basis $\delta_h$ of heaps, let $L_a$ prepend $a$, let $\Omega$ denote the empty heap vector and put
$$
 S=M^{-1/2}\sum_a (L_a+L_a^*).
$$
The $L_a$ are isometries and $L_a^*$ removes a tip $a$ when possible, giving zero otherwise. We prove
$$
 \liminf_{\ell\to\infty}\frac{\|S\|}{\sqrt\ell}
 \ge \sqrt2\,(7/9)^2>0.855.
 \tag{11}
$$

Let $t(h)$ count tips and $|h|$ count letters. Use the trial vector with coordinates $f(h)=s^{|h|} 2^{t(h)}$ for $s=1/(2\sqrt\ell)$. To check summability write
$$
 P_\ell(u)=\sum_{j=0}^{\lfloor\ell/2\rfloor}
 \frac{\ell!}{(\ell-2j)!2^j j!} u^j.
$$
The bare generating series $Z(v)=\sum_h v^{|h|}$ equals $1/P_\ell(-v)$ as a formal series. Indeed marking a subset of tips with alternating signs cancels all nonempty heaps, and a marked matching can be removed to leave an arbitrary heap. Also $X^\ell P_\ell(-X^{-2})$ is the characteristic polynomial of the zero-diagonal tridiagonal matrix with successive off-diagonal entries $\sqrt1,\ldots,\sqrt{\ell-1}$. Expanding the last row gives the matching recurrence $P_j=P_{j-1}+(j-1)uP_{j-2}$ after substitution. All eigenvalues have absolute value strictly below $2\sqrt\ell$ by row sums, so the rational series converges at $v=s^2$. The tip factor is bounded for each fixed $\ell$.

Under the probability proportional to $f(h)^2$, mark tips independently with probability $3/4$. For $J$ marked tips, the weight of any particular marked subset on $h$ is proportional to $s^{2|h|}3^J$. By removing the marked tips, the distribution of $J$ is proportional to the terms of $P_\ell(3/(4\ell))$. The ratio of term $j+1$ to term $j$ is
$$
 \frac{3(\ell-2j)(\ell-2j-1)}{8\ell(j+1)}.
$$
It decreases and for $j/\ell\to b\in(0,1/2)$ tends to $3(1-2b)^2/(8b)$, crossing one at $b=1/6$. Thus $J/\ell\to1/6$ in probability. Indeed outside any fixed neighborhood the ratios are separated from one already at half that distance, giving geometrically small tails. Since $J$ conditional on $h$ has variance at most $\ell$ and mean $3t(h)/4$, we obtain $2t(h)/\ell\to4/9$.

Prepending a uniform pair creates one tip and hides $j$ old tips where $j$ counts distinct tips hit. For a fixed $h$, the average of $2^{-j}$ is $(1-t(h)/\ell)^2+O(1/\ell)$ by sampling two slots with replacement and correcting repeated slots and hits to one tip. Therefore
$$
 \frac{\langle f,S f\rangle}{\|f\|^2}
 =4\sqrt M\,s\,\mathbb E[2^{-j}],
$$
where the expectation includes the heap and pair. The integrand is bounded by one and converges in probability to $(7/9)^2$ after averaging over the pair. Since $4\sqrt M\,s/\sqrt\ell\to\sqrt2$, this proves (11).

### 4.1. A uniform estimate from finitely many moments

Write $L_u$ for prepending a heap and $\bar v$ for its reversal. Define
$$
 W_h=\sum_{uv=h}L_u L_{\bar v}^* .
$$
Then $W_h\Omega=\delta_h$ and
$$
 (L_a+L_a^*)W_h=W_{ah}+\mathbf1_{a\text{ a tip of }h}W_{a^{-1}h},
 \tag{12}
$$
where $a^{-1}h$ removes the tip. For clarity, the $L_a$ terms account for cuts of $ah$ placing the initial $a$ in the prefix. In $L_a^*L_u$, if $u$ starts with $a$ up to swaps, the tip cancels and the resulting terms account for all cuts of $a^{-1}h$. If every letter in $u$ is disjoint from $a$, the adjoint commutes through $L_u$, giving precisely the cuts of $ah$ with the initial $a$ in the suffix. In the remaining case the first obstruction is a different intersecting letter and $L_a^*L_u=0$. This proves (12).

For any polynomial $p$ of degree $\le k$, write $p(S)\Omega=\sum c_h\delta_h$. Induction using (12) gives $p(S)=\sum c_h W_h$. Put
$$
 H_k=\binom{\ell+2k}\ell,\qquad
 A\delta_h=\sum_{uv=h,\ |u|\le k}\delta_u\otimes\delta_v.
$$
The images are orthogonal for different $h$, and each has at most $H_k$ terms because the vector of slot counts for such a prefix sums to at most $2k$. Thus $\|A\|\le\sqrt{H_k}$. With $C_{u,\bar v}=c_{uv}$, understood as zero when $|uv|>k$, we have $p(S)=A^*(C\otimes I)A$. Each coefficient occurs at most $H_k$ times, so $\|C\|_{\rm HS}^2\le H_k\sum_h|c_h|^2$. In particular
$$
 \langle\Omega,S^{2k}\Omega\rangle^{1/(2k)}
 \ge H_k^{-3/(2k)}\|S\|.
 \tag{13}
$$
The dependence on $\ell$ matters. A bound with an uncontrolled constant for each fixed level would be insufficient.

## 5. Moving the mass estimate to the real matrix

For integers $k$ with $2k\le n-\ell$,
$$
 \mathbb E\,\mathrm{tr}\,Y^{2k}\ge
 \left(\prod_{i=0}^{k-1}\frac{\binom{n-\ell-2i}{2}}{B}\right)
 \langle\Omega,S^{2k}\Omega\rangle .
 \tag{14}
$$
To see this, expand the left side into walks from a fixed $U_0$ and Gaussian pairings of steps. Each pairing matching equal four-sets contributes $d^{-k}$, and all terms are nonnegative. A return contributing to the right-hand vacuum moment has $k$ creations and $k$ tip removals. Each removal matches the corresponding occurrence, uniquely since equal letters cannot commute. Start with the elements of $U_0$ in increasing order in $\ell$ slots. On creation, replace the elements of the two specified slots by a pair of never-used vertices, putting the smaller vertex in the lower slot and recording the old values. On removal, restore those old values. All later creations still present at removal are disjoint from this letter, and any intervening changes on its slots have already been undone. Thus the same four-set is used and the walk returns.

This map is injective into walks with pairing. Reading the first occurrence of each pair recovers its slots from the outgoing elements, and the incoming values determine the update. Second occurrences use the recorded restoration. The count at the $(i+1)$-st creation is $\binom{n-\ell-2i}2$, while the vacuum weight per return is $M^{-k}$. This proves (14). We need only this subfamily of pairings. This lower estimate does not impose any restriction on which additional pairings contribute to the real model.

Now fix $k=100000\ell$. The prefactor in (14) to power $1/(2k)$ tends to one, since every factor is $1-O(k/(n-\ell))$. Also
$$
 H_k\le(e\cdot200001)^\ell<2^{20\ell},\qquad
 H_k^{-3/(2k)}\ge 2^{-30/100000}\ge1-30/100000.
$$
By (11)–(14), $\liminf (\mathbb E\,\mathrm{tr}\,Y^{2k})^{1/(2k)}/\sqrt\ell>0.8545$. Draw an eigenvalue uniformly including multiplicities and divide by $\sqrt\ell$ to give a random variable $X$, with the Gaussian sample also random. For large $n$ we have
$$
 \mathbb E X^{2k}\ge 0.8545^{2k},\qquad
 \mathbb E X^{4k}\le 1.17^{4k}
$$
by (10) applied also at $2k$. On $|X|<0.854$ the contribution to the displayed moment of order $2k$ is at most half its lower bound for large $k$. Cauchy–Schwarz on the complement and symmetry under $g\mapsto-g$ give
$$
 \mathbb E F(0.854\sqrt\ell)
 \ge\tfrac18(0.8545/1.17)^{4k}
 \ge 2^{-200000\ell-3}=:b_\ell.
 \tag{15}
$$

## 6. Sample thresholds and concentration

The map $g\mapsto Y$ has Euclidean-to-operator norm at most $\sqrt{6M/B}$. Indeed on pairs form $G_{IJ}=g_{I\cup J}$ for disjoint $I,J$, zero otherwise. Its Frobenius norm is $\sqrt6\|g\|_2$. Map $\delta_U$ isometrically to
$$
 M^{-1/2}\sum_{I\subset U,\ |I|=2}\delta_{U\setminus I}\otimes\delta_I .
$$
The compression of $I\otimes G$ equals $\sqrt d\,Y/M$ because a nonzero entry has a unique common $(\ell-2)$-subset. This proves the Lipschitz claim for the norm and for every ordered eigenvalue by the variational principle.

We use the usual [Gaussian concentration inequality](https://www.tifr.res.in/~piyush.srivastava/teaching/mon-2018-toolkit/docs/gaussian-concentration-1.pdf) for a Lipschitz function. For completeness, a sufficient version follows by taking independent Gaussian vectors $g,g'$ and rotating $g_t=g\cos t+g'\sin t$ through $[0,\pi/2]$. For a smooth $K$-Lipschitz function $u$, Jensen's inequality first replaces $\mathbb Eu$ by $u(g')$ in the centered exponential moment, then averages the exponential of $-(\pi/2)\lambda\nabla u(g_t)\cdot g_t'$ over uniform $t$. Since $g_t'$ is standard Gaussian independent of $g_t$, the result is bounded by $\exp(\pi^2\lambda^2K^2/8)$. Smooth approximation preserves the bound by convolution and passage to the limit. Hence either one-sided deviation of size $s$ has probability at most $\exp(-2s^2/(\pi^2 K^2))$.

At distance any fixed positive multiple of $\sqrt\ell$ this gives $e^{-\Omega(n^2/\ell)}=e^{-\omega(\ell)}$. Applying it to (10) with the dimension factor as in Section 3 proves the norm part of (1). For the other part let $j=\lceil Db_\ell/2\rceil$ and order eigenvalues decreasingly. From (15), the probability that $\lambda_j\ge0.854\sqrt\ell$ is at least $b_\ell/2$. Indeed the fraction is below $b_\ell/2$ on the complementary event and is always at most one. Consequently $\mathbb E\lambda_j\ge0.8535\sqrt\ell$ for large $n$, by the upper deviation bound. The lower deviation bound now puts $\lambda_j\ge0.853\sqrt\ell$ except with probability $e^{-\Omega(n^2/\ell)}$. This proves (1).

Finally, for every $r\ge1$ the Gaussian pairing expansion gives $\mathbb E\,\mathrm{tr}\,Y^{2r}\le(2r-1)!!$. Each pairing has at most $d$ choices at each first occurrence and at most one at each second occurrence, since a prescribed symmetric difference uniquely determines the next set. Odd moments vanish. Thus $\mathbb E\,\mathrm{tr}\,e^{sY}\le e^{s^2/2}$ by symmetry and the nonnegative even series. Exponential Markov gives $\mathbb E F(t)\le e^{-t^2/2}$ for $t>0$. On (1), $L>0.85\sqrt\ell$. This proves (2) by a deterministic cutoff and the exceptional probability. The constants in (3) use $0.85^2/(2\log 2)>0.52$ and $0.73\cdot1.167<0.853$.

## 7. What happens to a split Gaussian guide?

Here we make the obstruction precise at logarithmic levels. Take $\ell=4m=\Theta(\log n)$, for example $4\lfloor(\log_2 n)/4\rfloor$. Let $h$ be a new vector of independent standard real Gaussians on four-sets, independent of $Y$ under the null. For each $U$ define
$$
 Z_U=\sum_{\pi}\prod_{A\in\pi}h_A,
 \qquad b=\frac{\ell!}{(4!)^m m!},
 \qquad \psi=Z/\|Z\|.
$$
The sum runs over the $b$ unordered partitions into four-sets. This is the symmetric product guide restricted to distinct indices. It is defined almost surely, since at least one coordinate is a nonzero polynomial.

**Theorem 2.** Let $P$ project onto eigenvalues of $Y$ above a cutoff $t=t(Y)$ which, with probability tending to one, lies between $c_0\sqrt\ell$ and $0.853\sqrt\ell$ for a fixed $c_0>0$. Use $\ge$ for the projection (or assume strict slack at the upper endpoint). Under the null, with probability tending to one,
$$
 e^{-O(\ell\log\ell)}\le p:=\|P\psi\|^2=o(1).
 \tag{16}
$$
The same statements hold for the joint probability of producing the symmetric distinct-index component from the raw product and passing the spectral projection. For either version, a test that reports planted on a successful projection after a uniformly random number of amplitude amplification iterations in $\{0,\ldots,J-1\}$, $J\ge D^\eta$ for any fixed $\eta>0$, reports planted under the null with probability $1/2+o(1)$.

**Proof.** Each monomial uses distinct variables. Two different partitions, including partitions of different sets, have an unmatched centered factor. Thus $\mathbb E ZZ^t=bI$. Also $\mathbb E\psi\psi^t=I/D$ exactly. Indeed the transformation $h_A\mapsto h_A\prod_{i\in A}\sigma_i$ for arbitrary signs multiplies each coordinate by the corresponding subset character, killing off-diagonals, while permutations equalize the diagonal. Independence and the fixed-cutoff trace estimate in Section 6 give $\mathbb E p\le e^{-c_0^2\ell/2}+o(1)$, hence $p=o(1)$ in probability.

For the other direction, conditional on $Y$ let $r=\mathrm{rank}(P)$. The nonnegative polynomial $V=\|P Z\|^2$ in $h$ has degree at most $2m$ and mean $br$. We use the [polynomial sublevel inequality, Theorem 8](https://intlpress.com/site/pub/files/_fulltext/journals/mrl/2001/0008/0003/MRL-2001-0008-0003-a001.pdf#page=12) with degree parameter and moment parameter both $2m$ and standard Gaussian measure. For $r>0$ this gives
$$
 \Pr(V\le m^{-4m}br\mid Y)\le 2Cm\,(m^{-4m})^{1/(2m)}=O(1/m).
$$
By (1), $r/D\ge 2^{-200010\ell}$ with high probability. Also $\|Z\|^2\le m bD$ with probability at least $1-1/m$ by Markov. Taking the ratio proves (16).

To include the symmetric projection, embed $\delta_U$ isometrically as the uniform unit vector over the $m!b$ **ordered** partitions of $U$ in $m$ four-set registers. The adjoint applied to $(h/\|h\|)^{\otimes m}$ gives $\sqrt{m!/b}\,Z/\|h\|^m$. Thus the joint probability is
$$
 p_{\rm joint}=\frac{m!}{b\|h\|^{2m}}V\le p.
$$
By Markov, $\|h\|^2\le m\binom n4$ with high probability. Using $D\ge(n/\ell)^\ell$ and $4m=\ell$, the lower bound just proved for $V$ gives
$$
 p_{\rm joint}\ge
 m^{-5m} 2^{-200010\ell}\ell^{-\ell}
$$
with high probability. Hence either probability $p_*$ is at least $D^{-o(1)}$, since $\log D=\Theta(\ell\log n)$ here.

Writing $p_*=\sin^2\theta$, $0\le\theta\le\pi/2$, the two reflections about the initial state and the marked subspace give a planar rotation by $2\theta$ up to overall sign. The success probability after $j$ iterations is $\sin^2((2j+1)\theta)$. Its average over the indicated range equals
$$
 \frac12-\frac{\sin(4J\theta)}{4J\sin(2\theta)}
$$
by summing the cosine series, with limiting interpretation at endpoints. By (16), $J\sin(2\theta)=2J\sqrt{p_*(1-p_*)}\to\infty$ in probability. Boundedness gives the asserted unconditional probability. This already exceeds the allowed null error. The conclusion persists for implementations whose total output probability differs by $o(1)$. This proves Theorem 2.

### 7.1. One explicit level comparison at the same signal

Let the observation be $T$ as in the card, choose $c=0.99$, $s=\sqrt{1-c^2}$, and independently draw standard noise $W$. Use $T_+=cT+sW$ for the operator and $h=sT-cW$ for the guide. Under the null these are independent standard arrays, by orthogonal invariance. Conditional on the planted signs their means are $c\beta x_A$ and $s\beta x_A$, respectively, with $x_A=\prod_{i\in A}x_i$. Choose
$$
 \beta=\frac{2\cdot1.18}{c n\sqrt{2\ell}}.
$$
Write $d_j=\binom j2\binom{n-j}2$. The ideal unit vector on $j$-sets with coordinates $x_U/\sqrt{\binom nj}$ has mean energy $c\beta\sqrt{d_j}$ for the normalized operator built from $T_+$. This follows by diagonal sign conjugation of the regular adjacency matrix. Its noise energy has mean zero and variance at most one, since $\mathbb E Y_j^2=I$ by independence and the unique reverse step. Thus the noise energy is $o_{\Pr}(\sqrt j)$. At $j=2\ell$ the mean divided by $\sqrt j$ tends to $1.18$. At $j=\ell$ it tends to $1.18/\sqrt2<0.853$.

The classical level-$2\ell$ norm test with threshold $1.173\sqrt{2\ell}$ therefore has both errors $o(1)$ by (1) and the planted Rayleigh quotient. For example, start from a standard Gaussian vector in dimension $D'=\binom n{2\ell}$, normalize it and take $k'=\lceil 1000\log D'\rceil$ matrix powers. With high probability its absolute overlap with a conditionally fixed eigenvector attaining the operator norm is at least $1/D'$ by independence of the start and the matrix. Indeed the unnormalized scalar component is standard Gaussian and the starting norm is at most $2\sqrt{D'}$ with high probability. Thus the $k'$-th root of the resulting norm retains at least a factor $e^{-1/1000}$ of the operator norm, enough for the stated threshold. The test costs $O(\binom n4+D'd_{2\ell}\log D'\,\mathrm{poly}(\ell,\log n))$ real-arithmetic time by loading the tensor and enumerating neighbors on demand. This is an explicit comparator, with no optimality claim.

At level $\ell$, a cutoff $(1-o(1))c\beta\sqrt{d_\ell}$ lies inside Theorem 2. Even exact preparation and spectral reflections fail its null-error test when acceptance is defined there. Counting tensor loading or charging for the projections cannot remove that error. The same obstruction applies at $1/\sqrt2$ times the sample maximum by (1), and at $1/\sqrt2$ times the upper norm benchmark. In particular the analogue of a bound $n^{-g\ell}$ with fixed $g>0$ on the expected null fraction at these cutoffs is impossible. The halving calculation explains why the distinction between polynomial decay in $n$ and polynomial decay in $D$ affects the proposed acceleration.

This leaves open higher cutoffs outside the proved range, guides correlated with the operator under the null, other decision rules and the full runtime comparison in PC-5977.
