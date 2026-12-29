# From dense Boolean tables to dense permutation tuples

**PC-11611 (PC-011611) · Full Solution to the implication question**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Yes. The Boolean conjecture implies the permutation conjecture, including inverse access and joint laws on unequal domains. In fact the permutation statement is equivalent to the Boolean statement with a polynomial loss in the logarithm of the table length. The main step is a local sampler for a tuple of permutations. Weighting its random bits by the desired output density preserves Boolean blockwise min-entropy up to a controlled loss. We condition on arbitrary entire edge clocks of an interchange process and run a logarithmic Sobolev argument simultaneously on all restrictions of the permutation. A cap on the cost of a restriction handles components of very different sizes. The reverse reduction uses the relative order of pairs. We do not deduce the dimension-free Boolean bound from the permutation conjecture.

## 1. Statements and quantitative result

We use the definitions of [Physics Commons PC-11611](https://openrsi.foundation/openrsi-physics/commons/p/PC-011611/). The implication question appears in the discussion of Conjectures 1.2 and 1.5 in [*QMA vs. QCMA and Pseudorandomness*](https://arxiv.org/pdf/2411.14416#page=9), §1.6, question 1. The single-permutation issue is question 2 there. The [compressed permutation oracle paper](https://arxiv.org/abs/2509.18586) concerns another way of analyzing queries to uniform permutations. We use ordinary coherent table queries throughout. All analytic and sampling estimates needed below are proved here.

Advantage means the absolute difference of an algorithm's mean acceptance probabilities under the specified source and the corresponding uniform law. Its computation between queries is unrestricted. Put $0\le\delta\le1$. Write $\ln$ for natural logarithms and $\log_2$ for binary logarithms.

* **B** asserts an advantage bound $C T^a\delta^b$ for every $T$-query quantum algorithm on an $m$-bit table whose law gives each prescribed pattern on $j$ distinct coordinates probability at most $2^{-(1-\delta)j}$. The comparator is $m$ independent fair bits.
* $\mathbf B_{\log}$ allows the bound $C T^a(1+\log_2 m)^c\delta^b$.
* **P** asserts a bound polynomial in $T$ and the $\log_2 n_i$, times a positive power of $\delta$, for each fixed number of permutations. Write $\Omega=\prod_i S_{n_i}$, with uniform probability $U$ and $M=\sum_i n_i$. A restriction $C$ prescribes an injection on $s_i$ specified positions in component $i$. For $\mu$ on $\Omega$ the hypothesis is
  $$
  \mu(C)\le U(C)^{1-\delta},\qquad U(C)=\prod_i (n_i)_{s_i}^{-1}.
  $$
  Here $(n)_s=n!/(n-s)!$. An inverse prescription specifies exactly the corresponding forward pairs. Consistent mixed prescriptions reduce to the same form after duplicates are removed. Algorithms may choose component, direction and input coherently. Write $\mathbf P_1$ for the single-component statement.

Constants in B and $\mathbf B_{\log}$ are independent of $m$, with $a,c\ge0$ and $b>0$. Constants in P may depend on the component count.

**Theorem 1.** We have
$$
\boxed{\quad \mathbf B\ \Longrightarrow\ \mathbf B_{\log}
\ \Longleftrightarrow\ \mathbf P_1\ \Longleftrightarrow\ \mathbf P.\quad}
$$
More precisely, put $L=\lceil\log_2(2M)\rceil$ for $M\ge2$. From $\mathbf B_{\log}$ with the indicated exponents one obtains, for $T\ge1$,
$$
\operatorname{Adv}_{\mathrm P}
\le C' T^a L^{9a+c+2b+2}\delta^{\min(b,1/2)}.                 \tag{1}
$$
The estimate uses the sum of the sizes, so it has the required dependence for every fixed tuple length. The cases $M=1$ or $T=0$ have zero advantage. The theorem answers the existential question of whether either full conjecture implies the other. The equivalences in the box do not include the first arrow.

The main work is the implication $\mathbf B_{\log}\Rightarrow\mathbf P$. Simply writing a permutation and its inverse in binary would give tables for which uniform bits almost never represent a consistent pair. Instead, bits will describe swaps. In the proof, $f=d\mu/dU$ satisfies
$$
\mathbb E_U[f\mid C]\le \exp(\delta L\textstyle\sum_i s_i),\qquad
0\le f\le\exp(\delta ML),\qquad \mathbb E_U f=1.               \tag{2}
$$
A shuffle with endpoint $X$ will be reweighted by $f(X)$. Ordinary mixing suffices to check the output law. To check **every** bit pattern we need an upper bound on $\mathbb E[f(X)]$ even after an arbitrary collection of the random inputs has been prescribed.

**The reduction in isolation.** For $2^{-2L}\le\delta\le 2^{-18}L^{-2}$ we will construct a deterministic decoder on $O(ML^5)$ bits. Each entry in either direction costs $O(L^9)$ bit probes. View its output as the entire array of forward and inverse answers, which can be inconsistent on exceptional inputs. For every admissible $\mu$ there is a $2^{18}\delta L^2$-dense bit law such that
$$
\begin{aligned}
d_{\rm TV}(\text{decoded fair bits},\ (P,P^{-1})_{P\sim U})&\le 2^{-6L},\\
d_{\rm TV}(\text{decoded dense bits},\ (P,P^{-1})_{P\sim\mu})&\le 2^{-6L}.
\end{aligned}
$$
Here $d_{\rm TV}$ is the supremum over events of the absolute difference in their probabilities. The decoder depends only on the sizes. These assertions follow from (14), (16) and Lemma 6, since $3\cdot2^{-8L}+2^{-7L}\le 2^{-6L}$. The reduction thus separates the classical sampling argument from the quantum simulation.

The key point of the sampling argument is Lemma 5. At a restriction maximizing a penalized norm, even a swap that moves a pinned position has nonpositive contribution to the change of the norm. The other swaps mix the free positions, except for a small number of positions that can be pinned at low additional cost. Sections 2 and 3 quantify these two uses of the underlying graph.

## 2. Sparse graphs that tolerate restrictions

Use the following common integer parameters
$$
h=16L,\qquad d=1024L^2,\qquad \ell=2^{14}L,\qquad
A=64 L\ell^2/d=2^{24}L.                                                   \tag{3}
$$
Parallel edges are counted separately. The degree bound includes multiplicities.

**Lemma 2.** For every $n=n_i$ there is an undirected multigraph of maximum degree at most $2d$ with the following property. Whenever $S,W$ are disjoint, $|S|\le n/16$, $1\le |W|\le 2n/3$ and $|S|\le h|W|$, at least $d|W|/8$ edges join $W$ to the complement of $S\cup W$.

**Proof.** Take $d$ independent uniform permutations of the vertices. For each directed arc from a vertex to its image keep one undirected edge, omitting loops. For fixed $S,W$, put $w=|W|$. Let $Y$ count arcs from $W$ into $S\cup W$, including loops before omission. Any $j$ specified arcs among these $dw$ trials all land inside with probability at most $(3/4)^j$, by sampling without replacement within each permutation and independence between permutations. Indeed $|S\cup W|/n\le 1/16+2/3<3/4$. Expanding the product of one plus each indicator gives $\mathbb E 2^Y\le(7/4)^{dw}$. Thus
$$
\Pr[Y\ge 7dw/8]\le 2^{-dw/16},
$$
since $(7/4)^{16}\le 2^{13}$. For this $w$ there are at most $n^w(n+1)^{hw}$ choices, by padding a list of elements of $S$. The sum of the failure probabilities is at most $\sum_{w\ge1}2^{((h+1)L-d/16)w}<1$. The outgoing arcs alone give the claim. $\square$

Fix one such graph per component. The graphs may be hardwired. They can also be selected by exhaustive finite search.

**Lemma 3 (pruning).** Suppose $s<n/32$ vertices are pinned and $k$ edges unavailable in one component. Among the unpinned vertices one can set aside a set $B$ of size at most
$$
s/h+64k                                                        \tag{4}
$$
so that the remaining induced graph of available edges has at least $d|W|/16$ edges leaving every subset $W$ of at most half its vertices. The empty remainder is allowed.

**Proof.** Include the endpoints of unavailable edges with the pinned vertices to form $S$, of size $u\le s+2k$. If $u>n/16$, then $n<64k$, and we can set aside all free vertices. Otherwise start outside $S$. Repeatedly remove any nonempty set of at most half the current vertices violating the asserted expansion. Write $R$ for the union removed so far. After each removal fewer than $d|R|/16$ edges join $R$ to the surviving graph, by summing the cuts at removal. If $|R|\ge u/h$ first holds after a nonempty removal, the previous size was at most $u/h$ (also true at the first step when $u=0$). The new size is at most $(n-u+u/h)/2\le 2n/3$. Lemma 2 applied to $S,R$ contradicts the cut bound. Thus $|R|\le u/h$. The additional vertices set aside number at most $2k+(s+2k)/h$, as required. $\square$

## 3. An entropy inequality on the remaining positions

On any finite probability space write
$$
\operatorname{Ent}(Z)=\mathbb E[Z\ln Z]-(\mathbb E Z)\ln(\mathbb E Z),\qquad Z\ge0,
$$
with $0\ln0=0$. Conditioning splits this into the expected entropy within fibers and the entropy of their means, by direct expansion.

**Lemma 4.** Let $G$ be any remainder from Lemma 3 on $m$ positions, with uniform assignment of $m$ distinct labels. For $v\ge0$,
$$
\operatorname{Ent}(v^2)\le A\sum_{e\in G}\mathbb E(v-v^{e})^2,      \tag{5}
$$
where $v^e$ evaluates $v$ after transposing the two positions. The same constant works on a product of such spaces with the sum over all their edges.

**Proof.** The cases $m\le1$ are immediate. First, on $q$ equiprobable points, nonnegative $z$ satisfies
$$
\operatorname{Ent}(z^2)\le(2\ln q+3)\operatorname{Var}(z).
$$
Normalize $\mathbb E z^2=1$, discarding the zero case. On $[0,\sqrt q]$ the second derivative of $x^2\ln x^2$ is at most $2\ln q+6$ in the interior. Taylor's upper bound at $\mathbb E z\le1$, with continuity at zero, proves the inequality.

Expose the positions of a uniform assignment in a fixed order, revealing the label at each. At a step with $q$ choices left apply this inequality to the square roots of the conditional means of $v^2$ for those choices. For two choices couple completions by exchanging the current position $i$ with the location of the other label. The squared difference of square roots is at most the mean squared difference of $v$ by the reverse triangle inequality in $L^2$. Since variance is half the mean squared difference of two independent choices, the step contributes at most
$$
\frac{2\ln m+3}{2q}\sum_{j\ \mathrm{still\ available}}
\mathbb E(v-v^{ij})^2
$$
after averaging the previous reveals. Here the set of available positions includes $i$. These contributions sum by the entropy identity. Average the exposure order uniformly. Each unordered pair is charged at its earlier reveal, with expected weight
$\sum_{q=2}^m 2(q-1)/(m(m-1))\cdot 1/(2q)\le 1/m$. Thus
$$
\operatorname{Ent}(v^2)\le\frac{2\ln m+3}{m}
\sum_{i<j}\mathbb E(v-v^{ij})^2.                                 \tag{6}
$$

For comparison with $G$, use the symmetric walk $K$ with probability $1/(4d)$ to take each incident edge and remaining probability to stay. The holding probability is at least $1/2$. The cut bound gives $\sum_{x\in W,y\notin W}K_{xy}\ge |W|/64$ for $|W|\le m/2$. To see the spectral estimate directly, for nonnegative $z$ supported on at most half the vertices, integrate the cut bound on level sets of $z^2$ to get
$$
\frac12\sum_{x,y}K_{xy}|z_x^2-z_y^2|\ge \frac1{64}\sum_x z_x^2.
$$
Cauchy–Schwarz and $\frac12\sum K_{xy}(z_x+z_y)^2\le 2\sum z_x^2$ give energy $\frac12\sum K_{xy}(z_x-z_y)^2\ge 2^{-13}\sum z_x^2$. Apply this to the positive and negative parts after subtracting a median. Their energies sum to at most the original energy, and the sum of their squared norms dominates squared deviation from the mean. All nonconstant eigenvalues are therefore at most $1-2^{-13}$ and are nonnegative by laziness. Hence
$$
|K^\ell_{ij}-1/m|\le e^{-2L}\le1/(2m).
$$

For each ordered pair take a length-$\ell$ walk from $i$ conditioned to end at $j$, then erase loops to obtain a simple path. Summed over all ordered pairs, the expected total uses of any one undirected edge are at most $2m\ell/(2d)=m\ell/d$. Indeed conditioning costs at most $2m$ against unconditioned paths ending at $j$, the endpoint events partition the paths, and with one walk started at every vertex the expected mass per vertex stays one. Loop erasure only decreases uses. An endpoint transposition along a simple path is a product of at most $2\ell$ edge swaps, going out and back with the last swap used once. Telescoping, Cauchy–Schwarz and invariance of the uniform assignment under each prefix give
$$
\sum_{i<j}\mathbb E(v-v^{ij})^2
\le (4m\ell^2/d)\sum_{e\in G}\mathbb E(v-v^e)^2 .
$$
Together with (6) this gives (5) since $4(2\ln m+3)\ell^2/d\le A$. For products, entropy is bounded by the sum of expected one-factor entropies. This follows by iterating the entropy identity and Jensen's inequality for the convex functional $\operatorname{Ent}$ (its convexity follows from the log-sum inequality, or Cauchy–Schwarz applied to its Hessian). $\square$

## 4. Mixing after arbitrary edge clocks are prescribed

Start the tuple at the identity. Each edge has an independent rate-one Poisson clock. At its rings exchange the labels at its endpoints, so that a table $\pi$ becomes $\pi\circ\tau_e$ for the corresponding transposition $\tau_e$. Use time
$$
D_0=24 LA,\qquad D=2D_0,\qquad \varepsilon=2^{-9L},\qquad r=2^{-8L}.
$$

**Lemma 5 (conditional expectation).** For any duration at least $D_0$, replace the clocks of any $k$ edges by arbitrary deterministic finite schedules. For the endpoint $X$ and any $f$ satisfying (2),
$$
\mathbb E f(X)\le \exp\big(\varepsilon+2^{16}\delta L^2 k\big).       \tag{7}
$$
The estimate is uniform in the number and times of the prescribed rings.

**Proof.** Apply the transition operators to $f$ in backward time starting at the end of the schedule, writing $g$ for the evolving function. Between prescribed rings,
$$
\dot g=\sum_{e\ \mathrm{available}}(g^e-g).
$$
This generator follows by considering the probabilities of zero or one ring in a short interval. Each prescribed ring replaces $g$ by $g^e$, using any fixed order for ties. At the end of the backward evolution, evaluation at the identity gives the desired expectation. We may first replace $f$ by $(1-\lambda)f+\lambda$ for $0<\lambda<1$ to ensure positivity, then take $\lambda\downarrow0$. This preserves (2).

Start $p$ at $p_0=1+2^{-12L}$ and increase it according to $\dot p=(p-1)/A$ up to $p_1=2^{12L}$, then keep it constant. This takes at most $D_0$ since $\ln((p_1-1)/(p_0-1))\le24L$. Put
$$
w(C)=\sum_i\min(s_i,n_i/32),\qquad
\eta(p)=32\delta L(p/p_0)^{1/h}\le64\delta L.
$$
Restrictions are indexed by the actual prescriptions, even when two prescriptions describe the same subset of $\Omega$. Consider the finite maximum
$$
H=\max_C\{\ln\|g\|_{p,C}-\eta(p)w(C)\},\qquad
\|g\|_{p,C}=(\mathbb E_U[g^p\mid C])^{1/p}.                       \tag{8}
$$
Include the empty restriction. Any deterministic position swap merely permutes these restrictions without changing their weights. In particular, prescribed rings do not change $H$.

Initially, $g^{p_0}\le g\exp((p_0-1)\delta ML)$ and $\sum_i s_i\le32w(C)$. By (2),
$$
H(0)\le (p_0-1)ML.                                               \tag{9}
$$
We estimate the derivative at **any** maximizing $C$. Denote expectation under $U$ conditioned on $C$ by $\mathbb E_C$, and set $Z=\mathbb E_C g^p$. The derivative of the log norm is
$$
\frac{\dot p}{p^2}\frac{\operatorname{Ent}_C(g^p)}{Z}
+\frac{1}{Z}\sum_{e\ \mathrm{available}}\mathbb E_C[g^{p-1}(g^e-g)] .   \tag{10}
$$
Every edge summand in (10) is nonpositive. Indeed, $\|g^e\|_{p,C}$ is the norm on a restriction of the same weight and so is at most $\|g\|_{p,C}$. Apply Hölder. If both endpoints are unpinned, the transposition preserves the fiber and we obtain the stronger estimate
$$
\mathbb E_C[g^{p-1}(g^e-g)]
\le -\frac{2(p-1)}{p^2}\mathbb E_C(g^{p/2}-(g^e)^{p/2})^2.      \tag{11}
$$
To see this, average with the swapped expression and use
$(x-y)(x^{p-1}-y^{p-1})\ge4(p-1)(x^{p/2}-y^{p/2})^2/p^2$,
by Cauchy–Schwarz on the integral of $t^{p/2-1}$ between $x$ and $y$.

We now split the entropy in (10). In each component with $s_i<n_i/32$ set aside the vertices of Lemma 3, using the number of prescribed edges in that component. In every other component set aside **all** its unpinned vertices. Let $B$ denote the union of the sets put aside. Every refinement $C'$ obtained by specifying the labels on $B$ has
$$
w(C')-w(C)\le w(C)/h+64k=:J.                                    \tag{12}
$$
Indeed saturated components cost nothing more, and the other increments are bounded by (4). This is why no balance of the component sizes or conditional density assumption is necessary.

For each such refinement, maximality in (8) gives $\mathbb E_{C'}g^p\le Z\exp(p\eta J)$. The entropy of these fiber means is at most $Zp\eta J$ since their mean is $Z$. Within the fibers, the remaining labels are uniform independently across components under the **reference measure**. Apply (5) to $g^{p/2}$ and average to obtain
$$
\operatorname{Ent}_C(g^p)
\le Zp\eta J+A\sum_{e\ \mathrm{in\ remainders}}
                 \mathbb E_C(g^{p/2}-(g^e)^{p/2})^2 .             \tag{13}
$$
Each edge in this sum is available and has both endpoints free. Since $A\dot p\le p-1$, (11) absorbs the entire edge term in (10). Subtracting the weight derivative $\dot\eta w(C)=(\dot p/p)\eta w(C)/h$ cancels the other term involving $w(C)$. This proves
$$
\dot H\le 64k\,\eta\,\dot p/p .
$$
Formally the finite maximum is locally Lipschitz between jumps and the estimate holds almost everywhere, since it holds for every active term. There are only finitely many prescribed jumps. Integrating gives an increment at most $64k(64\delta L)\ln p_1\le2^{16}\delta L^2k$.

Finally the empty restriction gives $\ln\|g\|_\infty\le H+(\ln|\Omega|)/p_1$, since each atom has mass $1/|\Omega|$. Together with (9) the two endpoint errors sum to at most $2ML\,2^{-12L}\le\varepsilon$. This proves (7). $\square$

## 5. Lifting a law to the clock inputs

Use duration $D$. Let $\mathbb P$ be the law of the independent clocks, and $q$ the density of their endpoint $X$ relative to $U$. Then
$$
1-r\le q\le 1+r.                                                \tag{14}
$$
Indeed, at time $D_0$ apply (7) with $k=0,\delta=1$ to each point density $|\Omega|\,1_{\{x\}}$, which satisfies (2). The half-time density $q_0$ is at most $e^\varepsilon\le1+r$. The full density is the group convolution of two copies of $q_0$ by independent increments. Its upper bound follows by averaging. For the lower bound, convolution of the nonnegative function $1+r-q_0$ with itself is nonnegative, giving $q\ge2(1+r)-(1+r)^2=1-r^2$.

Define a probability measure $\mathbb Q$ on the same random inputs by
$$
\frac{d\mathbb Q}{d\mathbb P}=\frac{f(X)}{Z_*},\qquad
Z_*=\mathbb E_{\mathbb P} f(X)\in[1-r,1+r].
$$
Under $\mathbb Q$ the endpoint has density $q/Z_*$ relative to $\mu$. Thus the change in mean of any $[0,1]$-valued test from $\mu$ to this endpoint law is at most $2r/(1-r)\le3r$. Under $\mathbb P$ the corresponding error against $U$ is at most $r$.

We now work in the range
$$
2^{-2L}\le\delta,\qquad \delta_*:=2^{18}\delta L^2\le1.           \tag{15}
$$
Give each edge its own independent stream of fair bits under $\mathbb P$, interpreted as independent uniforms on $[0,1)$ using binary expansions. The first uniform generates a Poisson count of mean $D$ by its inverse distribution function. The next uniforms give independent ring times, scaled by $D$, one per ring. This yields the specified clocks, since counts on disjoint time intervals have the independent Poisson laws by multinomial splitting. Null ambiguities of binary expansions remain null under $\mathbb Q$.

For **any** event $E$ depending on $k\ge1$ streams, condition under $\mathbb P$ on those entire streams. Almost surely their schedules are finite, so (7) implies
$$
\mathbb Q(E)\le\mathbb P(E)\frac{\exp(\varepsilon+2^{16}\delta L^2 k)}{1-r}
\le\mathbb P(E)\exp(2^{17}\delta L^2k)
\le\mathbb P(E)2^{\delta_* k}.                                  \tag{16}
$$
Here $-\ln(1-r)\le2r$, and (15) absorbs the endpoint errors. This also bounds the factor by $e^k$. For a prescription on $j$ bits in any finite selection from the streams, $k\le j$ and $\mathbb P(E)=2^{-j}$. Thus under $\mathbb Q$ the finite Boolean table is $\delta_*$-dense. The table has exactly the uniform law under $\mathbb P$. No algorithm needs to evaluate $f$, generate a sample from $\mu$, or perform the change of measure.

## 6. A bounded local decoder in both directions

Use integers
$$
R=16D,\qquad H_*=64dD,\qquad b_*=128L,\qquad F=2^{b_*}.
$$
For each edge retain the first $b_*$ bits of each of the first $R+1$ uniforms, one for the count and $R$ for times. There are $E_0\le Md$ edges. In the trivial case with no edges all components are singletons by Lemma 2 and the advantage is zero. Otherwise the table length is
$$
m=E_0(R+1)b_*=O(ML^5).
$$
Each count prefix gives a dyadic interval of length $1/F$. Use a fixed table returning the count if the interval lies in a single count cell with value at most $R$. Otherwise return a failure flag. Boundary points can be included in the failure test. This finite lookup can be hardwired. For a conservative implementation, enclose each of the $R+1$ cumulative probabilities through count $R$ in an interval of length less than $1/F$ by approximating $e^{-D}$ with rational bounds and flag every closed dyadic cell intersecting an enclosure. We use this latter rule, which makes at most three cells ambiguous per threshold. Times are compared by their prefixes.

For a fixed schedule with rings in order $e_1,\ldots,e_t$, the endpoint table is $\tau_{e_1}\circ\cdots\circ\tau_{e_t}$. To compute its value at a position, trace incident swaps in decreasing time. To compute its inverse, trace them in increasing time. At the current position read all the incident edge records and choose the next ring in the chosen direction strictly beyond the last time examined. Stop when none remains. Truncate after $H_*$ swaps, giving a fixed default on failure or overflow, and use deterministic tie rules. One may use an extra scan to check for overflow. This defines two total functions on every bit table. We require agreement with the intended permutations only on a common good event.

**Lemma 6.** With probability at least $1-2^{-7L}$ under either $\mathbb P$ or $\mathbb Q$, both functions agree with $X$ and $X^{-1}$ everywhere. They each use $O(L^9)$ bit probes per input.

**Proof.** We bound three failure events. In each estimate involving specified streams, the bound under $\mathbb P$ can be multiplied by $e$ per involved stream to cover $\mathbb Q$ by (16).

1. For one count $Y$ the probability of exceeding $R$ is at most $2^{-R}e^D$ by $\mathbb E 2^Y=e^D$. Count ambiguity has probability at most $3(R+1)/F$. A union bound gives $e E_0(2^{-R}e^D+3(R+1)/F)$.
2. Even including unused uniforms among the $R$ time slots per edge, a prefix collision between two distinct slots has probability $1/F$ under $\mathbb P$. A union bound gives $e^2(E_0 R)^2/F$.
3. A trace making at least $j=H_*$ swaps contains a length-$j$ walk with strictly ordered rings. For a specified walk (parallel edges distinguished) the expected number of such ring selections in one time direction under $\mathbb P$ is $D^j/j!$. Indeed if an edge occurs $a_e$ times, the number of ordered choices of distinct slots there is $(Y_e)_{a_e}$, of mean $D^{a_e}$ by summing the Poisson series. Given the counts, each selection has probability $1/j!$ of the prescribed ordering. This handles repeated edges. There are at most $M(2d)^j$ walks and at most $j$ streams per walk. Using $j!\ge(j/e)^j$ (integrate $\ln x$), we get the bound
   $$
   2M (2d)^j e^j D^j/j!\le 2M(e^2/32)^j .
   $$

For clarity, $d\le2^{8L}$, $D<2^{30}L^2\le 2^{17L}$, $E_0\le2^{9L}$, $R+1\le2^{20L}$, and $D\ge32L$ for $L\ge2$. Using $e<3$ and $2^{-R}e^D\le2^{-14D}$, each of the three bounds is at most $2^{-9L}$. Their sum is at most $2^{-7L}$. Outside these events the prefixes give every needed ring in the correct order, and the truncation never interferes. Each scan costs at most $2d(R+1)b_*$ bit probes, and $H_*+1=O(L^4)$ scans suffice. This proves the claim. $\square$

A reversible simulation records the deterministic computation, XORs the answer into the target and uncomputes the record. Pad branches to the same query budget using dummy lookups into fresh scratch registers that are also uncomputed. The component, direction and input can all be in superposition. Thus a coherent query costs $O(L^9)$ Boolean queries including cleanup. In-place access, if desired, follows on good tables by computing, swapping registers and clearing with the inverse. Allocate fresh workspace per simulated query so this procedure is a unitary circuit even on bad tables. The **same** good event guarantees the entire algorithm is simulated correctly, independent of adaptivity or $T$.

## 7. Completing the implication

Invoke $\mathbf B_{\log}$ on the simulated algorithm with the table laws in (16). By the endpoint comparison and Lemma 6, the triangle inequality gives
$$
\operatorname{Adv}_{\mathrm P}
\le 4r+2\cdot 2^{-7L}
 + C\big(O(T L^9)\big)^a(1+\log_2 m)^c(2^{18}\delta L^2)^b. \tag{17}
$$
In (15), the additive errors are at most $\delta$, and $1+\log_2 m=O(L)$. Outside this range there are two elementary bounds. If $\delta<2^{-2L}$, then $\delta ML\le L2^{-L-1}\le 1$ and $M\sqrt\delta\le1$. By (2) the positive part of $f-1$ has mean at most $e^{\delta ML}-1\le2\delta ML\le2L\sqrt\delta$, bounding total variation. If $2^{18}\delta L^2>1$, then $1\le 2^{18\beta}L^{2\beta}\delta^\beta$ for $\beta=\min(b,1/2)$. This proves (1) in every case, including $\delta=0$.

The proof used a single joint density $f$ on the full product. In particular it never simulated one component by assuming that its conditional law given the others met a density hypothesis.

## 8. The reverse comparison with a size factor

Given a Boolean table of length $m$ with law $\nu$, form a permutation of $2m$ positions. Under a uniform permutation, list the unordered image pairs for the fixed consecutive pairs of positions. Conditional on this list, the $m$ orientation bits (increasing or decreasing within each pair) are independent fair bits by the $2^m$ equally likely choices. Draw the list with this same law, independently draw the orientation string from $\nu$, and orient each pair accordingly.

A prescription of $k$ distinct input-output pairs touches $u\le\min(k,m)$ pairs of positions. For a fixed list it is impossible or fixes exactly $u$ orientations. Hence its probability is at most
$$
(2m)_k^{-1}2^{\delta u}.
$$
The same reasoning covers inverse prescriptions. For $k>0$ the average of the first $k$ terms in the decreasing list $\log_2(2m),\ldots,\log_2 1$ is at least the full average $\alpha_m=\log_2((2m)!)/(2m)>0$. Consequently the law is permutation-dense with parameter $\min(1,\delta/\alpha_m)$, since parameter one is always valid. Two forward queries, a comparison and two unqueries implement a clean coherent orientation query. The uniform comparator gives a uniform string exactly. Thus $\mathbf P_1$ implies $\mathbf B_{\log}$ since $\alpha_m\ge1/2$ (pair consecutive factors in the factorial).

The implication $\mathbf P\Rightarrow\mathbf P_1$ is immediate, completing Theorem 1. While $\alpha_m$ grows on the order of $\log m$, a polynomial in $\log(2m)$ of unspecified degree need not be absorbed by the resulting density gain. The converse with dimension-independent Boolean constants remains unresolved here. Neither conjecture is assumed to hold unconditionally.
