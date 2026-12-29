# Quantum memory lower bounds for the symmetric-group hidden subgroup problem with measured responses

**PC-11598 · Partial result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Consider the hidden subgroup problem on $S_{2n}$ with a fixed coset labelling. Suppose every query writes the label into a fresh register and the response is immediately measured. The algorithm keeps the label, may choose arbitrary entangled inputs adaptively, and has unrestricted workspace for up to $k$ calls at a time. At each batch boundary it may carry all classical data and $q$ qubits forward. We prove that polynomially many calls with worst-case success $2/3$ require
$$
q+8k\ \ge\ \log_2(n!)-O(\sqrt n).
$$
For $q=0$ this forces batches of size $\Omega(n\log n)$ even with nonuniform queries and reuse of the same labels. For $k=1$ it forces nearly $\log_2(n!)$ persistent qubits. We also give a finite tradeoff for streams of coset states, and locate the compression threshold for one such state by a product of two Plancherel dimensions. The two main ingredients are a trace norm estimate for quantum instruments and a reduction that controls later queries to labels observed inside an earlier batch. The unrestricted coherent oracle in the card remains open.

## 1. Statement and relation to previous bounds

Put $K=S_n$, $m=n!$, $G=S_{2n}$, $N=|G|$ and $p=p(n)$, the number of partitions of $n$. Use $n\ge2$. Identify two ordered blocks of $n$ letters and let $s$ exchange corresponding letters. Write
$$
B=K\times K,\qquad W=B\rtimes\langle s\rangle\le G,\qquad
h_a=(a,a^{-1})s\quad(a\in K).
$$
These $m$ distinct involutions exchange the blocks. The null hypothesis has subgroup $\{1\}$. The other hypotheses have $H_h=\{1,h\}$ with $h=h_a$. For a uniform $a$, write $\mathbb E_h$ for expectation. The left coset of $x$ is $\{x,xh\}$. In particular for fixed $x,y$,
$$
\Pr_h[xh=y]\le 1/m. \tag{1}
$$
Every hypothesis is an input allowed by the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011598/). A successful list of generators gives a decision by checking for a nonidentity entry.

**Access model.** Fix a label alphabet of size $L\ge 2N$. One may take $L=2^{\lceil\log_2(2N)\rceil}$, so labels have polynomial length. This choice suffices to test an algorithm required to handle every labelling in the card. The extra space in the alphabet is used in Section 4.2. For each hypothesis choose once a uniformly random injection from its cosets to the alphabet. The resulting function $f$ stays fixed. A call acts on the address and an arbitrary reference by
$$
\mathcal M_f(X)=\sum_y |y\rangle\langle y|\otimes P_y X P_y,\qquad
P_y=\sum_{x:f(x)=y}|x\rangle\langle x|\otimes I.
$$
This is evaluation into a blank register followed immediately by computational-basis measurement of that register. The classical result is available. The address and reference are returned. There is no other access to $f$.

There are $R$ batches of lengths $\ell_j\in[1,k]$ totalling $T$. Within each, arbitrary finite quantum operations, classical control and workspace are allowed. At its end, conditional on the classical record, the entire quantum output has dimension at most $D=2^q$. This includes any ancillas that could later be used, including halves of entangled states. The last batch may simply return the decision bit. We use fixed call slots. Variable lengths with given maxima can be padded to these maxima by ignored basis queries, including after stopping, using a separate register. Classical records may be arbitrarily long and finite. We impose no uniformity or gate bound.

Use $\|X\|_1=\operatorname{tr}\sqrt{X^\dagger X}$ throughout, without a factor $1/2$. Let $P_0$ and $P_h$ be final classical output distributions averaged over the respective **fixed** injections. Define
$$
Z_n=\sum_{\lambda\in\widehat K}d_\lambda^{-2},
\qquad
b_n(D)=\min\left\{1,
   (Dp^2/m)^{1/8},\ (D Z_n p/m)^{1/12}\right\},
$$
where $d_\lambda$ is the dimension of a complex irreducible representation.

**Theorem 1 (measured responses).**
$$
\boxed{\displaystyle
\mathbb E_h\|P_h-P_0\|_1
\le R\,2^k\left[b_n(D)+9kT\sqrt{D/m}\right].} \tag{2}
$$

**Theorem 2 (streams).** If each call instead provides a fresh independent coset state of the same subgroup, the same memory rules give
$$
\mathbb E_h\|P_h-P_0\|_1
  \le\sum_{j=1}^R(2^{\ell_j}-1)b_n(D). \tag{3}
$$
In (2) and (3) the single-state quantity $\beta_n(D)$ defined in Section 2 may replace $b_n(D)$.

**Consequences.** Success at least $2/3$ on every promised labelling gives left side at least $2/3$ for the binary decision. For each $(c,v)=(p^2,8),(Z_np,12)$, when $D\le m$ we have $\sqrt{D/m}\le(Dc/m)^{1/v}$. Thus
$$
q+vk\ge\log_2 m-\log_2 c-v\log_2(15RkT). \tag{4}
$$
This also holds trivially if $D>m$. We prove $p\le e^{3\sqrt n}$ and $Z_n=2+o(1)$ below. The second inequality halves the coefficient of $\log_2 p$ at the cost of increasing the coefficient of $k$. For polynomial $T$ they give the bound in the abstract and $q+12k\ge\log_2 m-\log_2 p-O(\log n)$. More quantitatively, if $q+8k\le(1-\epsilon)\log_2 m$ for fixed $\epsilon>0$, then $T\ge m^{\epsilon/16-o(1)}$ by $R\le T$ and $k=O(\log m)$ (take $k$ to be the maximum batch length). The even degrees alone suffice for a worst-case obstruction. Extra fixed letters also preserve the argument.

**Position relative to prior work.** The involutions are the standard rigid-graph instances. [Hallgren, Rötteler and Sen, Sections 2–4, in particular the definition before Corollary 3 and Corollary 14 of the arXiv version](https://arxiv.org/pdf/quant-ph/0511148) treat adaptive choices of measurements on fresh batches of coset states, with classical results passed on. See also [Moore and Russell, Theorem 1](https://arxiv.org/pdf/quant-ph/0511149). The order $\Omega(n\log n)$ for such measurements is already known. The present extensions are the quantitative cost of retaining quantum information and the passage to arbitrary adaptive inputs with reusable measured labels. For example, a query may repeat an address, compare its label to any earlier result, and use that comparison in the next query. A fresh coset state alone does not supply that fixed label table. For the general model of bounded quantum memory between samples see [Chen et al., Definition 4.20](https://arxiv.org/pdf/2111.05881). The polynomial query upper bound of [Ettinger, Høyer and Knill](https://arxiv.org/abs/quant-ph/0401083) concerns unrestricted resources between queries and does not give polynomial gate complexity.

## 2. How much of one coset state survives compression?

For a group element $u$ let $U(u)|x\rangle=|xu^{-1}\rangle$ in the right regular representation on $\mathbb C[W]$. The difference of the alternative and null coset states on $W$ is $U(h)/|W|$. Indeed the alternative is an equally weighted mixture of normalized coset vectors and equals $(I+U(h))/|W|$. The difference has trace norm one.

An instrument here has a classical outcome and a quantum output of dimension at most $D$ for each outcome. It suffices for an upper bound to refine each outcome to one Kraus matrix $A_i$ by recording the Kraus index. Forgetting this index can only decrease the sum of trace norms by the triangle inequality. Thus the matrices have at most $D$ rows and $\sum_i A_i^\dagger A_i=I$. This description follows by resolving any discarded environment in an orthonormal basis, with pure ancillary inputs obtained by purification. We use that channels contract trace norm even on non-Hermitian matrices. Indeed an isometric dilation preserves the norm, and partial trace contracts it by the dual formula $\|X\|_1=\max_{V\ {\rm unitary}}|\operatorname{tr} VX|$ on square matrices, obtained from a singular value decomposition. The corresponding test after partial trace is $V\otimes I$.

Define the retained norm
$$
\beta_n(D)=\sup_{\{A_i\}}\frac1{|W|}
      \mathbb E_h\sum_i\|A_i U(h) A_i^\dagger\|_1.
$$
The instrument has no knowledge of $h$. The norm permits the final test to know $h$ after compression. For $G$ instead of $W$, the value is unchanged. Right multiplication by $W$ decomposes $G$ into freely acted-on orbits, each a copy of $W$. Restrict matrices to each orbit and use the triangle inequality for the upper bound. Recording the orbit and using the same instrument on each gives the reverse inequality.

Let $\lambda,\mu$ be independent with probabilities $d_\lambda^2/m$ and $d_\mu^2/m$, put $J=d_\lambda d_\mu$, and write $F_n(t)=\Pr[J\le t]$.

**Proposition 3 (compression).**
$$
 F_n(D/2)\le\beta_n(D)\le
 \mathbb E\min\{1,(Dp/J)^{1/8},(D Z_n/J)^{1/12}\}
 \le b_n(D). \tag{5}
$$

### 2.1. Elementary representation facts and the walk on swaps

For clarity, all finite group representation facts used in the proof are recalled here. An invariant inner product is obtained by averaging. Orthogonal complements then give a decomposition into irreducibles. An intertwiner of irreducibles is zero or an isomorphism by its kernel and image, and an endomorphism is scalar by taking an eigenvalue. Averaging $X\mapsto \rho(g) X\sigma(g)^\dagger$ therefore gives zero for inequivalent irreducibles and $(\operatorname{tr}X/d_\rho)I$ for identical ones in aligned bases. Applying this to matrix units gives orthogonality of matrix coefficients with squared norm $1/d_\rho$ for uniform measure, and orthonormality of characters. Inner product with the regular character gives multiplicity $d_\rho$ in the regular representation. Thus $\sum_\rho d_\rho^2$ is the group order, and the normalized matrix coefficients form a complete basis. Its conjugation-invariant functions are spanned by characters, since invariance forces scalar coefficient matrices in each block. This proves the class count for irreducibles. In $S_n$ cycle types give $p$ classes. For a product group the tensor products of irreducibles have orthonormal characters, hence are irreducible and distinct, and exhaust the sum of squared dimensions.

Take independent uniform swaps and write $\nu_{2r}$ for the law on $B$ of their product in $2r$ steps. In two steps the product is
$$
 (ab^{-1},a^{-1}b)=(x,b^{-1}x^{-1}b)
$$
with $x,b$ independent uniform. In representation $\lambda\otimes\mu$ its expectation is zero for $\lambda\ne\mu$, and $I/d_\lambda^2$ for $\lambda=\mu$. Indeed averaging the second factor over $b$ gives $\overline{\chi_\mu(x)}I/d_\mu$, and averaging the first with this weight uses character orthogonality and conjugation invariance. Independence raises these scalars to power $r$. Taking the trace in the regular representation shows
$$
m^2\nu_{2r}(1)=\sum_\lambda d_\lambda^{4-2r}.
$$
The probability at any other point is at most that at the identity. Split into two $r$-step walks on $W$, use inversion symmetry, and apply Cauchy–Schwarz to the convolution. In particular
$$
\nu_4(g)\le p/m^2,\qquad \nu_6(g)\le Z_n/m^2. \tag{6}
$$

### 2.2. The rank estimate

Decompose the right regular space into $B$-isotypic spaces (all copies of a given irreducible grouped together), then join the types $(\lambda,\mu)$ and $(\mu,\lambda)$ whenever distinct. Each resulting block is invariant under all swaps because $s$ interchanges the two factors. All $B$-irreducibles in this block have dimension $J$. Its normalized dimension is the probability of the unordered pair under the product law above, since restriction to $B$ is two copies of its regular representation.

Restrict one Kraus matrix to one such block and call it $A$, with $C=(A^\dagger A)^{1/2}$ and $t=\operatorname{tr}C^2>0$ (zero terms can be dropped). For any unitary $V$ on the block,
$$
 \|A V A^\dagger\|_1^2=\|C V C\|_1^2
 \le t\,\operatorname{tr}(C V C V^\dagger). \tag{7}
$$
Polar decomposition gives the equality, since the partial isometry is isometric on the support. To see the inequality, test $CVC$ against a unitary $Y$ and apply Hilbert–Schmidt Cauchy–Schwarz to the trace of the product of $C^{1/2}Y C^{1/2}$ and $C^{1/2}V C^{1/2}$. The first squared norm is at most $t$ by Cauchy–Schwarz on $C,Y C Y^\dagger$.

Write $\mathcal A(X)=\mathbb E_h U(h) X U(h)^\dagger$ on the block. It is self-adjoint for the Hilbert–Schmidt inner product since the swaps are involutions. With $u=\mathbb E_h\|A U(h) A^\dagger\|_1/t$, (7) and the spectral theorem give
$$
 u^{4r}\le \big(\langle C,\mathcal A C\rangle/t\big)^{2r}
 \le \langle C,\mathcal A^{2r} C\rangle/t.
$$
The last step is Jensen's inequality for the even power with spectral weights of $C/\sqrt t$. Every correlation $\operatorname{tr}(C U(g) C U(g)^\dagger)$ is nonnegative by positivity. By (6), for $r=2,3$ the last expression is bounded by $p$ or $Z_n$, respectively, times the uniform $B$-average of that correlation divided by $t$.

On a type with space $V_\sigma\otimes M_\sigma$ (irreducible and multiplicity spaces), uniform conjugation averages the diagonal block to $I_{V_\sigma}\otimes C_\sigma/J$, where $C_\sigma$ is its partial trace over $V_\sigma$. Cross terms between distinct types average to zero. This follows from the intertwiner calculation above. Therefore the averaged correlation is
$$
 \frac1J\sum_\sigma\operatorname{tr}(C_\sigma^2)
 \le \frac{(\operatorname{tr} C)^2}{J}
 \le \frac{Dt}{J}.
$$
The first inequality uses positivity and the second uses $\operatorname{rank} C\le D$. Also $u\le1$ by (7). Summing over Kraus matrices gives total $t$ equal to the block dimension. Summing over blocks by the triangle inequality gives the middle upper bound of (5). For the last bound, Jensen and Cauchy–Schwarz give
$$
 \mathbb E[1/J]=(\sum_\lambda d_\lambda/m)^2\le p/m.
$$

For the lower bound decompose each joined block into $W$-irreducibles. Inside such an irreducible take any irreducible $B$-subspace $V$. The span $V+sV$ is invariant under $B$ and $s$, so is the whole irreducible and has dimension at most $2J$. On blocks with $2J\le D$ record the copy index and retain the entire irreducible space. On the other blocks use any trace-preserving instrument with a separate flag. Since the swap on each retained copy is unitary, its contribution is the dimension of that copy divided by $|W|$. This proves (5).

### 2.3. Bounds on the representation sums

The partition generating product follows by choosing each part's multiplicity. For $u>0$,
$$
 \log p\le un+\sum_{j\ge1}\frac1{j(e^{uj}-1)}
 \le un+2/u
$$
by expanding the logarithm and $\sum j^{-2}\le2$. Here and below $\log$ without a subscript denotes natural logarithm. Take $u=1/\sqrt n$.

We give an elementary argument for the boundedness of $Z_n$ to keep the estimates independent of representation asymptotics. Let $b=\lfloor n/2\rfloor$ and $r_0=\lfloor\sqrt b/4\rfloor$. In an irreducible representation simultaneously diagonalize $b$ disjoint transpositions. A sign pattern with $r$ minus signs forces dimension at least $\binom b r$ by permuting the pairs. Thus if $d<\binom b{r_0}$, the possible weights are $<r_0$ or $>b-r_0$. For all sufficiently large $n$ the gap exceeds two. An arbitrary transposition commutes with all but at most two chosen ones, so preserves the sum of the low weight spaces and the sum of the high ones separately. By irreducibility only one range occurs. Twisting by the sign character if necessary, let $r<r_0$ be the maximum weight, now in the low range.

Take a nonzero vector with $r$ specified negative pairs. It is fixed by every transposition disjoint from those pairs. Otherwise its negative projection for such a transposition would be nonzero. The projection commutes with the $r$ specified transpositions, so in a completed matching some nonzero simultaneous eigenspace component would have at least $r+1$ negative pairs, contradicting maximality since all maximal matchings are conjugate. It follows that the representation occurs in the permutation representation on ordered $2r$-tuples of distinct letters. Indeed the stabilizer fixes the vector, so mapping each tuple basis vector to the corresponding translate gives a surjection. The commuting endomorphism algebra of the tuple representation has dimension at most $(2r+1)^{2r}$, since its matrix entries are constant on orbits of pairs of tuples, determined by overlaps with the first tuple. Each distinct irreducible summand supplies a linearly independent isotypic projector. Allowing the sign twist gives at most $2(2r+1)^{2r}$ possibilities.

For $r=0$ the twisted representation is trivial, so the two possibilities before twisting are the trivial and sign representations. For $1\le r<r_0$ the contribution is at most
$$
 2\left(\frac{(2r+1)r}{b}\right)^{2r}
 \le 2(3/16)^{2r},
$$
using $\binom b r\ge (b/r)^r$. Each fixed positive $r$ contributes $o(1)$, and the geometric majorant bounds the tail. The remaining dimensions contribute at most $e^{3\sqrt n}(r_0/b)^{2r_0}=o(1)$. Hence $Z_n=2+o(1)$.

### 2.4. Interpretation of the compression bound

For any $t>0$, (5) implies
$$
 F_n(D/2)\le\beta_n(D)\le F_n(t)+(D Z_n/t)^{1/12}. \tag{8}
$$
This self-contained finite bound locates the transition up to a constant factor in dimension for fixed additive tolerance on the distribution function. For instance take $t=D Z_n/\delta^{12}$ for tolerance $\delta$.

An optional asymptotic interpretation uses one external input, [Bufetov, Theorem 1.1](https://arxiv.org/pdf/1001.4275). Under Plancherel measure $-\log(d_\lambda^2/m)/\sqrt n$ converges in probability to a constant $H>0$. Thus $\log(m/J)/\sqrt n$ converges to $H$ as the average of two such variables. For each fixed $\epsilon>0$,
$$
\begin{aligned}
 \log D\le\log m-(H+\epsilon)\sqrt n &\implies \beta_n(D)\longrightarrow0,\\
 \log D\ge\log m-(H-\epsilon)\sqrt n &\implies \beta_n(D)\longrightarrow1 .
\end{aligned}
$$
For the first line take $t=D e^{\epsilon\sqrt n/2}$ in (8). For the second use $D/2$ in its lower bound. This describes one state with the swap disclosed after storage. It gives no sufficiency claim for learning the unknown swap. Theorems 1 and 2 use only the finite estimates above.

## 3. Streams and a useful form of the instrument estimate

For $\ell$ independent coset states in $G$ the difference between the alternative and null inputs is
$$
 N^{-\ell}\sum_{\varnothing\ne I\subseteq[\ell]} U_I(h),
$$
where $U_I(g)$ acts as right multiplication by $g^{-1}$ simultaneously on the slots in $I$ and trivially elsewhere. For each nonempty $I$ the action of $W$ on the tuples is free, since even one changed slot determines $g$. Restricting an instrument to the orbits as in Section 2 bounds the average output norm of each normalized summand by $\beta_n(D)$.

Compare protocols in which successively more initial batches are null and all later ones are alternative for the same $h$. At the changed batch the previous transcript and memory have a common distribution independent of $h$. Condition on the transcript and absorb the fixed incoming state into the instrument. Its output includes every piece of classical information carried forward. For each $h$ the remaining operations form a channel, which contracts the norm even if it depends on $h$. Averaging and adding the batch bounds proves (3). In particular, this reasoning never assumes the memory in an actual alternative run is independent of $h$.

For the fixed oracle we need the following variant. Let $A_i$ be matrices from $\mathbb C[W]$ to spaces of dimension at most $D$ with $\sum_i A_i^\dagger A_i$ **diagonal in the group basis**, of trace $w$. Then
$$
 \mathbb E_h\sum_i\|A_i U(h) A_i^\dagger\|_1\le w\beta_n(D). \tag{9}
$$
If $w>0$, the matrices $A_i L_b/\sqrt w$, over all $i$ and $b\in W$, form an instrument, where $L_b|g\rangle=|bg\rangle$. Summing the translates of the diagonal gives $wI$. Left translations commute with $U(h)$, giving (9) upon cancellation of $|W|$. The case $w=0$ is immediate.

## 4. One fixed oracle with measured responses

The proof of (2) uses paths of addresses. Paths with the same label sequence can interfere. When two such paths differ in some slots, their addresses in exactly those slots are related by simultaneous multiplication by $h$. The difficulty is that the slots' labels remain meaningful to the rest of the algorithm. We first isolate what the suffix could learn by revisiting the affected cosets. We then control the surviving interference by (9).

### 4.1. Prefixes and address paths

For a fixed $h$, define experiment $E_j$ for $0\le j\le R$. Run the first $j$ batches with a uniform null injection. Under the null each measured label identifies one address to the analyst knowing the table. Equivalently, project the address onto a singleton and assign it its stored label, drawing a uniform unused label if new. Keep this address table private. At the boundary let $A$ be the set of distinct addresses visited and $\alpha$ their labels. If two different elements of $A$ are partners under $h$, return a fixed abort distribution. Otherwise choose a uniform alternative injection extending $\alpha$ on the specified cosets and use it for the rest. Thus $E_0$ is the actual alternative. The output of $E_R$ differs from the actual null only if the entire null path conflicts. By (1) and independence of the raw null path from $h$, the expected norm cost is at most $2\binom T2/m\le T^2/m$.

Compare $E_{j-1}$ and $E_j$ on a common null prefix through batch $j-1$, sampled **before** the conflict check. This raw prefix is independent of $h$. If the prefix conflicts, both experiments abort, giving zero difference.

Fix a raw prefix with $r$ previous calls, table $(A,\alpha)$ and incoming state. A mixed state can be treated by a convex decomposition independent of $h$. Set $\ell=\ell_j$, $r+\ell\le T$. For a prescribed label sequence $y$ of length $\ell$, insert singleton projections on the addresses before the responses and supply the prescribed labels. Write
$$
 v_i(z,y)\in\mathbb C^D,\qquad z=(z_1,\ldots,z_\ell)\in G^\ell
$$
for the resulting unnormalized output vector on refined branch $i$. Include the final classical record and any Kraus indices in $i$, padding spaces with zeros as necessary. Prescribed responses are fed as classical inputs. They do not project the address again. For a fixed function $f$ use $f(z)$ for the list of labels. Write $\Phi_{f,y,i}$ for the suffix channel from the retained memory to the final output with that record. Hidden Kraus refinements are ignored by the suffix. We may retain a copy of all measured labels in the record and ignore it if unused.

Expanding the projections $P_y$ in the query gives two identities.
$$
\begin{aligned}
 \sum_{z,i}\|v_i(z,f(z))\|^2&=1,\\
 \text{actual output for }f
 &=\sum_{z,z': f(z)=f(z')}\sum_i
 \Phi_{f,f(z),i}\big(v_i(z,f(z))\,v_i(z',f(z'))^\dagger\big).
\end{aligned} \tag{10}
$$
The first identity is the normalization of the experiment that additionally measures every address. The second uses linearity along each fixed classical branch. Each label outcome projects onto the sum of its singleton address projectors. In the density matrix expansion the ket and bra therefore have the same response at each call. Further branch-dependent operations act on both sides by the same Kraus index. These statements also hold with classical feedback inside the batch. We can define arbitrary trace-preserving behavior on histories impossible for a promised oracle, to make all prescribed experiments well defined.

Call a path good if among $A$ and all its addresses there are no **distinct** partners. Repeated occurrences of the same address are allowed. Put
$$
 b=kT/m,\qquad b_0=\min(1,b).
$$
With the raw prefix fixed, average the bad-path probability in the additionally measured alternative experiment over all $h$, assigning value zero to incompatible prefixes. The result is at most $b_0$. In fact, for each compatible $h$ the first new conflict has the same stopping probability as under null sampling. Before that address is observed, every previously visited distinct address represents a distinct coset. The repeated and fresh label laws have been identical, and the next singleton measurement precedes receipt of its label. Thus the processes couple through the first conflict. Under the null the path is independent of $h$, and there are at most $r\ell+\binom{\ell}{2}\le kT$ candidate pairs involving a current position. Use (1). This also bounds the mean bad mass in the null extension.

On a compatible prefix, the diagonal terms $z=z'$ of (10) for good paths match the good part of $E_j$ exactly. The labels on their distinct new addresses are a uniform injection from unused labels, and conditional on these labels the alternative completion is uniform. At the last batch the suffix uses no oracle, so the same equality holds. Bad paths in $E_j$ cost at most $b_0$ in expected norm. In the alternative expansion, for a given $z$ every possible $z'$ is obtained by choosing a subset of slots and multiplying by $h$ there. For each subset this is a bijection of all paths. Cauchy–Schwarz, (10) and $\|uv^\dagger\|_1=\|u\|\|v\|$ bound the part with bad $z$ by the square root of the measured bad mass for that table. The same holds for bad $z'$ with $z$ good. By Jensen the total cost is at most $2^{\ell+1}\sqrt{b_0}$ in expectation.

The remaining task is the sum over good, distinct pairs in (10).

### 4.2. A nonempty set of changed slots

Fix $\varnothing\ne I\subseteq[\ell]$, $d=|I|$. Write $x\in G^d$ for the addresses in these slots and $w$ for the other addresses in their original order. Denote their interleaving by $z(x,w)$, and write $xh=(x_1h,\ldots,x_dh)$. The second path is $z(xh,w)$. For brevity let $F$ be $A$ together with all entries of $w$. Both paths are good exactly when the following three conditions hold.

1. $F$ is compatible with $h$.
2. Neither $x$ nor $xh$ has an entry in $F$.
3. No two entries of $x$ are distinct partners.

Indeed if a moving address equals a fixed one, its partner in the other path conflicts, and vice versa. The internal partner condition is invariant under simultaneous multiplication. Repetitions within $x$ cause no difficulty.

Use an auxiliary uniform injection on **two disjoint copies** of $G$, with its first table $f_0$ extending $\alpha$ and its second called $f_1$. This is possible because $L\ge2N$. Supply $f_0(w)$ in unchanged slots and $f_1(x)$ in changed slots. For a good pair this is exactly the law of their common sequence of answers under the uniform alternative completion. Distinct entries of $x$ there represent different cosets disjoint from all fixed ones. Only these marginal label laws are needed, by linearity of the sum over paths. Both paths receive the same changed labels $f_1(x)$, even on the path through $xh$.

Group $x$ by its orbit $\mathcal O$ under simultaneous right multiplication by $W$. Each orbit has $|W|$ elements and one fixed equality pattern. Conditional on $f_0$, the marginal law of $f_1(x)$ is identical for every $x$ in that orbit. For the whole orbit draw a single sequence $y_I$ from this law, independent of $h$. It has the equality pattern of the orbit and uses labels outside the image of $f_0$. For fixed $w$ interleave $y_I$ with $f_0(w)$ to give $y$. Set
$$
 a_{i,w,x}=v_i(z(x,w),y),\qquad
 M_{i,w}|x\rangle=a_{i,w,x}\quad(x\in\mathcal O).
$$
We define these columns for **all** paths, including ones violating the three conditions. The artificial tables are a device to compare sums. They are never given to the algorithm.

We will use the following two normalization facts.
$$
 \sum_{i,w}M_{i,w}^\dagger M_{i,w}\text{ is diagonal on }\mathcal O,\qquad
 \sum_{\mathcal O}\mathbb E\sum_{i,w}\sum_{x\in\mathcal O}\|a_{i,w,x}\|^2=1. \tag{11}
$$
For the first assertion, two distinct orbit members differ at every moving slot, in particular the last. At that slot the singleton projections have orthogonal ranges. The later slots are all unchanged. Summing their singleton measurement paths and all later branches preserves the inner product by trace preservation, with the same table $f_0$ on both sides. More explicitly, fix the earlier unchanged addresses and branch record. After the last moving projection, the remaining Kraus products $K_j$ for that record obey $\sum_jK_j^\dagger K_j=I$, including the prescribed response at that projection. The sum of cross inner products is therefore zero. Sum over the earlier record as well. This is why the sum in (11) must include even incompatible unchanged paths. For the second assertion, expectations of squared column norms use only one path at a time. Restore $y_I=f_1(x)$ for each individual path and sum. This is exactly the normalized experiment that measures all addresses and uses $f_1$ on $I$ and $f_0$ elsewhere.

### 4.3. Removing the dependence of the suffix on the changed addresses

Fix the orbit, auxiliary data, $i,w$ and a compatible $F$. Write $a_x=a_{i,w,x}$ and $p_x=\|a_x\|^2$. Choose a reference alternative injection $f_*$ on cosets extending the assignments on $F$ from $f_0$, **avoiding all labels in $y_I$ everywhere**. Choose it uniformly under these conditions, independently of the column $x$. This is possible since there are $N/2$ cosets and at most $N$ distinct forbidden labels. For each good pair make $f_x$ by replacing the labels on the cosets of the entries of $x$ by the prescribed moving labels. This has precisely the required conditional law. On all remaining unassigned cosets the labels are a uniform injection avoiding the fixed and moving labels, by marginalization. No constraint from unused entries of either auxiliary table is imposed on the completion.

For clarity, given $h$ the good-pair contribution for this $I$ before any estimate is
$$
 \sum_{\mathcal O}\mathbb E_{f_0,y_I}\!
 \sum_{i,w:\ F\ \mathrm{compatible}}\!
 \mathbb E_{f_*}
 \sum_{x\in\mathcal O\ \mathrm{satisfying\ 2,3}}
 \Phi_{f_x,y,i}(a_x a_{xh}^\dagger).
$$
This equality follows term by term from (10) and the two marginal laws just proved. It concerns the average of operators before taking a norm. Different columns need not have the joint law of the original table.

We bound the cost of replacing the suffix for $f_x$ by the suffix for $f_*$. For a fixed reference, at each later call $t$ let $\Gamma_t$ be the channel from the $D$-dimensional memory up to just before that call using the reference, with all classical control included. For an $H_h$-coset $c$ put
$$
 g_t(c)=\operatorname{tr}\big(P_c\Gamma_t(I_D)\big),\qquad
 \sum_c g_t(c)=D,
$$
where $P_c$ projects the current address onto $c$ and acts trivially on the other systems. The record supplied at the start of the suffix is fixed. All these weights may depend on $h$ and the reference, but they are common to the columns of the orbit.

Telescope over calls using the reference up to the changed call and $f_x$ afterwards. At that call each altered coset $c$ contributes a change of classical flag times $P_c\Gamma_t(a_x a_{xh}^\dagger)P_c$. The trace norm of the latter is at most
$$
 \sqrt{p_xp_{xh}}\,\min\{1,g_t(c)\}.
$$
Indeed expand $\Gamma_t$ in Kraus matrices, apply the rank-one norm and Cauchy–Schwarz, and bound the projected mass for input $u$ both by $\|u\|^2$ and by $\|u\|^2g_t(c)$ using $uu^\dagger\le\|u\|^2 I_D$. The change of flag costs a factor at most two. Counting repeated cosets more than once can only increase this upper bound.

For any moving coordinate $j$ put $p(u)=\sum_{x:x_j=u}p_x$ on $G$, zero off its support. For one later query and that coordinate, the sum without the factor two is at most
$$
\begin{aligned}
 \sum_{u\in G}\sqrt{p(u)p(uh)}\sqrt{g_t(uH_h)}
 &\le \sqrt{2D\sum_{u\in G}p(u)p(uh)} .
\end{aligned} \tag{12}
$$
To obtain the left side as an upper bound, group the columns by $x_j$ and use the bijection $x\mapsto xh$ and $\min(1,g)\le\sqrt g$. Cauchy–Schwarz then counts each coset twice. The right side no longer depends on the reference. We can drop all compatibility indicators in this nonnegative bound. The column masses are independent of $h$. By (1) and Jensen its expectation is at most $\sqrt{2D/m}\sum_x p_x$. Thus after using (11), all suffix changes for this set $I$ cost at most
$$
 2 k T\sqrt{2D/m}. \tag{13}
$$
This estimate permits the suffix to choose addresses using the observed moving labels.

### 4.4. Summing the interference terms

After the replacement, for fixed $h$, reference, orbit, $w,i$, the suffix is a common channel on all retained columns. Move it outside the sum and contract trace norm. When $F$ is incompatible the sum is zero. Otherwise we need the norm of
$$
 \sum_{x\ {\rm satisfying\ 2,\ 3}} a_x a_{xh}^\dagger .
$$
Without conditions 2 and 3 the sum is $M_{i,w}U(h)M_{i,w}^\dagger$ upon identifying $\mathcal O$ with $W$ by a base tuple. The expected sum of these unrestricted norms, even including every $w$ for which $F$ is incompatible, is bounded by $\beta_n(D)$ by (9) and (11).

We give the cost of putting the restrictions back. Let $E$ consist of columns in the orbit with an entry in $F$. Each coordinate is injective on the orbit, so $|E|\le d|F|\le kT$. For $x\in E$ use
$$
 \mathbb E_h\sum_{x\in E}\sqrt{p_xp_{xh}}
 \le \sqrt{\sum_{x\in E}p_x}
     \sqrt{\sum_{x\in E}\mathbb E_h p_{xh}}
 \le \sqrt{b}\sum_x p_x .
$$
Here the $m$ possible images of a fixed tuple are distinct. The same estimate holds for $xh\in E$ by substitution. The columns violating condition 3 form a set invariant under $x\mapsto xh$. The sum of $\sqrt{p_xp_{xh}}$ on it is at most its total mass by the arithmetic-geometric mean inequality. Its expected mass is at most $\binom d2\sum_x p_x/m\le b\sum_x p_x$ by (1). These bounds hold also when restricted to compatible $F$, since the costs are nonnegative. Summing by (11) gives at most $2\sqrt b+b$.

Together with (13), one nonempty set of changed slots costs at most
$$
 \beta_n(D)+2\sqrt b+b+2kT\sqrt{2D/m}.
$$
There are $2^\ell-1$ sets. Adding the costs of Section 4.1 and bounding $\ell\le k$ gives, on averaging raw prefixes and counting only compatible ones, at most
$$
 2^k\big[\beta_n(D)+4\sqrt b+b+2kT\sqrt{2D/m}\big].
$$
Here we combined the diagonal error $b_0\le b$ with $(2^\ell-1)b$. Both $\sqrt b$ and $b$ are at most $kT\sqrt{D/m}$ since $kT,D\ge1$. By $T\le Rk$ the discrepancy $T^2/m$ between $E_R$ and the null costs at most $R2^k kT\sqrt{D/m}$. The total coefficient is at most $4+1+2\sqrt2+1<9$. The triangle inequality over the experiments proves (2). $\square$

## 5. Scope and checks

The obstruction applies even if computation within a batch is free. The single fixed labelling in Theorem 1 permits classical comparisons across arbitrary batches. The proof depends on immediate measurement into a classical label and on the quantum dimension at the boundaries. In particular (10) uses equality of the two label histories. A coherent response used for interference or uncomputation need not obey that expansion. A single batch containing all polynomially many calls can also fall outside the useful range of (2). No conclusion about polynomial gate complexity with the card's unrestricted coherent access, or about algorithms given the two graphs directly, follows.

The companion verifier tests finite identities and inequalities, including the parts involving dependent query histories. It supplies reproducible error checks. The general statements follow from the arguments above.
