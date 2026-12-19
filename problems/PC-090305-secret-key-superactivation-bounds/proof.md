# Restrictions on classical bipartite superactivation and the Prettico–Acín candidates

**Scope.** This is a partial answer to [PC-90305](https://github.com/OpenRSI-Foundation/physics-commons/issues/2941), in the finite classical model of the proposal. Write $K$ for its key rate, with total variation secrecy and a passive observer. I obtain three results.

1. For a source with joint slices $`M_e=(p(a,b,e))_{ab}`$, merge proportional nonzero slices and drop zero slices. Put $`P=\sum_e M_e`$, $r=\mathrm{rank}P$, and let $s$ count the remaining slices. **Each member of a superactivating pair must have $`s>r`$**. Section 2 gives extra restrictions when $s=r+1$. Moreover, on at least one side the columns $M_e v$ must be linearly dependent for **every** positive $v$, or the analogous condition must hold for $M_e^T u$ for every positive $u$. This follows from an exact zero-rate criterion under two full column rank hypotheses, with no upper limit on the ranks. The proof uses tensor powers to force symmetry of a matrix and then extracts a nonnegative rank-one basis.
2. **The symmetric source of Prettico and Acín at $q=1/5$ already has positive key by itself.** Thus their proposed pair cannot give strict superactivation at any Werner parameter. A four-round pooling protocol after an initial filter gives $`K(Q_{1/5})>0.0014`$ bits per sample. More generally a single filter gives positivity for $`q>(15-\sqrt{217})/2`$. Up to and including that endpoint, their matching step with **any** zero-key partner yields a source with a degradation separator. I also determine the exact range of both the degradation and less-noisy separator tests for this family. I use the honest probabilities determined by their state and main tables, and address an inconsistent appendix below.
3. **The Werner source of the same paper has zero key up to $p\simeq0.580362669$** starting at $p=0$, and cannot raise the rate of any independent source there. I determine the exact endpoints of the two separator tests. The smaller one, $p\simeq0.570720298$, corrects the conjectural intrinsic-information transition at $1/2$. Between the endpoints this gives bound information. Neither separator endpoint is assumed to be the true distillation threshold.

These statements concern the two classical distributions with the specified classical measurements for Eve. No quantum purification is given to Eve. All thresholds below are defined exactly.

## 1. Operational and comparison facts

For context, [Gohari, Günlü and Kramer (GGK), Theorem 4, Eq. (43) and Proposition 1](https://arxiv.org/abs/1709.05174) give a positivity test and a less-noisy comparison. The following arguments include the directions needed here.

### Extraction and filters

For finite observations $X,Y,Z$, any rate below $H(X|Z)-H(X|Y)$, if positive, is achievable. Here and below logarithms of probabilities are base two. To see this, on $m$ independent copies assign each $x^m$ an independent uniform pair of bins of rates $`R_1>H(X|Y)`$, $`R_2>0`$ with $`R_1+R_2<H(X|Z)`$, rounding bit lengths down. Publish bin one and keep bin two. Given $y^m$, decode a unique word in bin one of conditional probability at least $2^{-m(H(X|Y)+\eta)}$. For small enough $`\eta>0`$, the law of large numbers and a union bound on bin collisions give vanishing expected error. For each $z^m$ discard from its conditional law the words of mass above $2^{-m(H(X|Z)-\eta)}$. The average discarded mass tends to zero. For $D$ bin pairs the sum of variances of the retained bin masses is at most the largest retained word mass, by independence. Hence the expected sum of absolute deviations from their means is at most $`\sqrt{D\,2^{-m(H(X|Z)-\eta)}}`$. Restoring the discarded mass gives vanishing average total variation from uniform bin pairs independent of Eve. Marginalization and the triangle inequality give secrecy of bin two with bin one public. Fix a binning with small sum of the two errors. This proves the claim, also for general side observations by the same conditional-probability argument.

Given nonnegative vectors $`u_0,u_1,v_0,v_1`$, put

```math
 d_{ij}(e)=u_i^T M_e v_j,\qquad d_{ij}=\sum_e d_{ij}(e).
```

A sufficient condition for $`K>0`$ is

```math
 \sum_e\sqrt{d_{00}(e)d_{11}(e)}>\sqrt{d_{01}d_{10}}. \tag{1}
```

It may be applied to any fixed power of the source. Indeed each party outputs a local bit with probabilities proportional to the two vector entries at their observation, using a common small scaling on that side and rejecting with the remaining probability. They announce only success. In $N$ retained trials, $N$ even, each party accepts just two complementary alternating words, keeping their index bit. Given both accept, the four probabilities are proportional to $`(d_{00}d_{11})^{N/2}`$ on each diagonal and $`(d_{01}d_{10})^{N/2}`$ off it. The error is at most $\rho^N$, where $`\rho=\sqrt{d_{01}d_{10}/(d_{00}d_{11})}<1`$.

On agreement the bit is fair and Eve's laws $`L_0,L_1`$ are alternating products of the normalized diagonal laws and their reverse order. Their affinity is $h^N$, with $h$ the left side of (1) divided by $`\sqrt{d_{00}d_{11}}`$. Under the probability law $`\sqrt{L_0L_1}/h^N`$ on the common support, the log likelihood ratio has mean zero and variance $O(N)$ by independence and alternation. Chebyshev's inequality gives
$`\sum\min(L_0,L_1)\ge (1-o(1))h^N 2^{-N^{2/3}/2}`$.
The binary entropy dominates twice the smaller posterior probability, so this bounds the conditional entropy on agreement from below. Revealing agreement can only lower Eve's conditional entropy of the bit. Bob's conditional entropy is at most the binary entropy of the error, $O(N\rho^N)$ if $`\rho>0`$, and zero otherwise. Since $`h>\rho`$, a fixed sufficiently large even $N$ gives a positive extraction gap. Each fixed filter with nonzero success probability can be repeated on disjoint blocks, retaining a fixed number below its expected yield and aborting on shortage. Independence conditional on the success flags and the law of large numbers justify this step, including all discarded observations of Eve. This proves (1) for the rate convention in the question.

### Comparisons and separators

For row-stochastic channels $W,V$ on the support of the same input, write $W\succeq V$ if $I(U;W)\ge I(U;V)$ for every joint law of the input and auxiliary $U$, with the channel applied to the input alone. Equivalently, for all strictly positive row weights $m$ and real directions $h$,

```math
 \sum_e \frac{(hW)_e^2}{(mW)_e}
 \ \ge\ \sum_j \frac{(hV)_j^2}{(mV)_j}. \tag{2}
```

Outputs identically zero are omitted. Indeed the mutual-information comparison is Jensen concavity of $H(mW)-H(mV)$ on the probability simplex. Its second derivative gives (2) on tangent directions. Adding a multiple of the base law to a direction contributes equally on both sides. Homogeneity and continuity of entropy finish the equivalence. One can restrict to any subset of inputs. Two useful consequences are as follows.

* If two inputs give identical $W$ laws they give identical $V$ laws. If they give $W$ laws of equal support, the $V$ laws also have equal support, by approaching either endpoint in (2).
* For nonnegative input weights $a,b$, the affinity of $aW,bW$ is at most that of $aV,bV$. In (2) take $m=a+t b,h=a$, using limits for zeros. Since $xy/(x+t y)=(x-x^2/(x+t y))/t$, the sum of this expression over outputs is smaller for $W$. Integrate against $t^{-1/2}dt/\pi$ from zero to infinity to obtain $\sqrt{xy}$ per output, with zero terms interpreted by continuity.

A **separator** has joint slices $N_j\ge0$ of rank one summing to $P$, so that Alice and Bob are conditionally independent given $J$. Its channel on an input $ab$ is $N_j(a,b)/P(a,b)$. A less-noisy certificate means Eve dominates this channel. A degradation certificate requires that Eve can simulate it by a stochastic matrix. The latter is equivalent to zero intrinsic information. For completeness, each processed posterior is a convex mixture of the original posterior matrices. The achievable average conditional mutual information is obtained by mixing such mixtures with average mixing weights equal to the original probabilities of Eve. The convex hull of the graph of mutual information over this compact simplex is compact in finite dimension (any convex combination can be shortened by affine dependence). The minimum is attained by a finite mixture, implemented by Bayes' rule, and is zero exactly for product posteriors.

If $p$ has a less-noisy certificate, then for **every** independent $q$

```math
 K(p\otimes q)=K(q). \tag{3}
```

Indeed replace the $p$-coordinates of Eve by separator outputs one at a time. Conditional on the transcript and the other outputs, each channel still acts only on its input, so the chain rule and the less-noisy inequality show that leakage about Alice's key cannot increase. This argument works for arbitrary finite-round discussion and private randomness. The joint honest law is unchanged. The replacement source can be simulated with $q$ alone by publicly sampling the separator values and sampling the two sides independently conditional on them. For keys of alphabet size $D$ and total variation and reliability errors at most $`\epsilon<1/2`$, the original conditional entropy given Eve and transcript is at least $(1-\epsilon)\log D-h_2(\epsilon)$ by coupling to a uniform key conditional on these observations. The simulated conditional entropy is at least as high, and Bob's conditional entropy given his key is at most $h_2(\epsilon)+\epsilon\log D$ by conditioning on error. Apply the extraction argument to independent repetitions of this fixed protocol, including all public values on Eve's side. Divide by its blocklength and let errors vanish. This proves the upper bound, and ignoring $p$ gives the reverse. Taking $q$ constant gives $K(p)=0$ since independent local randomness stays conditionally independent given an interactive transcript (each fixed transcript imposes separate conditions on each party's coins).

The proposal states the obstruction for two less-noisy-certified factors. Equation (3) is stronger and is already stated in [Mergen, Theorem 2, December 13 draft](https://www.gokhanmergen.com/agentic-information-theory/papers/secret-key-rank-two-eavesdropper.html). In particular the suggested [Pauwels–Gisin–Renner family, Appendix G and Outlook](https://arxiv.org/abs/2607.25838) is excluded even with an arbitrary partner.

## 2. A higher-rank zero-rate criterion

Merging proportional slices loses no information, since the original symbol inside each group can be resampled independently given the group. Use the merged slices throughout. Define

```math
 U(v)=[M_1v,\ldots,M_s v],\quad V(u)=[M_1^T u,\ldots,M_s^T u].
```

Call a pair $`u,v>0`$ regular if both matrices have column rank $s$. If any regular pair exists, regular pairs are dense among positive pairs, by the nonzero minors. The hypothesis is generic for unconstrained positive arrays with $s\le\min(|\mathcal A|,|\mathcal B|)$, as seen by perturbing slices concentrated on distinct diagonal cells.

**Theorem.** If a regular pair exists, then $K=0$ if and only if there is a real $s\times r$ matrix $D$ satisfying all of the following finite tests.

```math
\begin{split}
 &D\mathbf1=\mathbf1,\qquad N_j=\sum_e D_{ej} M_e\ge0,\qquad \mathrm{rank} N_j=1,\\
 &D^T\mathrm{diag}(m)D\preceq\mathrm{diag}(D^T m)
 \quad\text{for every cell }m=(M_e(a,b))_e . \tag{4}
\end{split}
```

Here $m$ is a column. The coefficients may be signed. The order in the last line is positive semidefinite order. Thus this case of the less-noisy separator question in [Abin and Gohari, Remark 2](https://arxiv.org/abs/2502.00294) has an affirmative answer.

For sufficiency, the last inequality extends to every nonnegative linear combination of cells. For positive output masses $m,n=D^Tm$, it says $\mathrm{diag}(m)^{1/2}D\mathrm{diag}(n)^{-1/2}$ has operator norm at most one. Applying its transpose gives (2) for Eve and the separator, since every output direction $h$ for Eve maps to $hD$ for the separator. On strictly positive input priors all output masses are positive. Apply (3).

### From filtered bits to a symmetric matrix

Suppose $K=0$. For all positive $u,v$ and arbitrary real $f,g$, set $`m_e=u^T M_e v`$, $L=\mathrm{diag}(m)$. Then

```math
 4 f^T P g\ \le\ \|L^{-1/2}(U(v)^T f+V(u)^T g)\|^2 . \tag{5}
```

This is the filtered quadratic test of [Mergen, Proposition 1](https://www.gokhanmergen.com/agentic-information-theory/papers/secret-key-rank-two-eavesdropper.html), in a slightly weakened uncentered form. Indeed apply failure of (1) to $u\pm t f,v\pm t g$ for small $t$. The left side of (1) has quadratic coefficient
$`f^TPg-\tfrac12\|L^{-1/2}(U(v)^T f+V(u)^T g)\|^2`$. The right side has coefficient $-f^TPg-(f^TPv-u^TPg)^2/(2u^TPv)$. Dropping the extra square yields (5). The same test holds on every tensor power since a positive block rate gives a positive original rate.

If $U^Tf=0$, scaling $f$ arbitrarily forces $f^TP=0$. Similarly $\ker V^T\subseteq\ker P$. Thus even **without regularity**

```math
 \mathrm{col}P\subseteq\mathrm{col}U(v),\qquad
 \mathrm{col}P^T\subseteq\mathrm{col}V(u). \tag{6}
```

In particular $`r>s`$ implies positive key and $r=s$ at zero key forces regularity.

At regular $u,v$, (6) gives a unique real $T=T(u,v)$ with $P=U T V^T$. Put $C=L^{1/2}T L^{1/2}$. On $n$ copies with product base weights $u^{\otimes n},v^{\otimes n}$, the two normalized maps in (5) are surjective onto $\mathbb R^{s^n}$. Hence

```math
 4x^T C^{\otimes n} y\le\|x+y\|^2\qquad\text{for all real }x,y .
```

Taking $y=-x$ makes the symmetric part of $C^{\otimes n}$ positive semidefinite for every $n$. For every complex $w$, evaluating that part on $w^{\otimes n}$ gives $`\Re[(w^* C w)^n]\ge0`$. A complex number with this property is real nonnegative, since a nonzero argument in absolute value at most $\pi/2$ first exceeds $\pi/2$ at some multiple at most $\pi$. Thus $C$ is Hermitian by polarization. Taking $y=x,n=1$ now gives

```math
 0\preceq T\preceq L^{-1}. \tag{7}
```

This use of all powers is important. A single real quadratic form only sees the symmetric part.

### Extracting the rank-one slices

The range $S$ of $T$ has dimension $r$. It equals the preimage of $\mathrm{col}P$ under the injective $U(v)$, and, by symmetry, the preimage of $\mathrm{col}P^T$ under $V(u)$. The first depends only on $v$, the second only on $u$, so it is fixed over all regular pairs. Also $\mathbf1\in S$, since $U(v)\mathbf1=Pv$.

Take a basis $`b_1,\ldots,b_r`$ of $S$, let $B$ collect these columns and let $`F_i=\sum_e (b_i)_e M_e`$. By varying $v$ and $u$ in open sets, $F_i$ has column and row spaces contained in those of $P$. Factor $P=G H^T$ with both factors of column rank $r$ and write $`F_i=G A_i H^T`$. Put $x=G^T u,y=H^T v$, and

```math
 X=[A_i y]_i,\qquad Y=[A_i^T x]_i .
```

Both are invertible because $U B=G X,\ V B=H Y$ have rank $r$. Write $T=B R B^T$ with $R$ positive definite. Cancelling $G,H^T$ gives $I=X R Y^T$, hence

```math
 R^{-1}=Y^T X=[x^T A_i A_j y]_{ij}. \tag{8}
```

Symmetry for all regular pairs forces $`A_i A_j=A_j A_i`$, as $x,y$ range independently over open sets.

Fix one regular pair. On the space with basis $A_i y$, use the positive definite inner product given by (8), i.e. $\langle A y,B' y\rangle=x^T A B' y$ for matrices in the span of the $A_i$. Each $A_k$ is self-adjoint for this inner product. Indeed write $`A_k A_i y=C' y`$ with $C'$ in that span. Then
$`\langle A_k A_i y,A_j y\rangle=x^T A_j C' y=x^T A_j A_k A_i y`$, and interchanging $i,j$ gives the same value. The commuting self-adjoint maps are simultaneously diagonalizable over the reals, by successively diagonalizing on the common eigenspaces. Their span has dimension $r$ by invertibility of $X$, so it is the **entire** diagonal algebra in this basis.

Use the $r$ coordinate projections $Q_j$ in this diagonalization as the new basis of the span. The corresponding coefficient vectors in $S$ form a matrix $D$. They sum to $\mathbf1$ by injectivity of the basis correspondence and $P=G I H^T$. The resulting $`N_j=G Q_j H^T`$ have rank one. In the new basis (8) is diagonal with entries $`u^T N_j v>0`$ at **every** regular pair since $`Q_i Q_j=\delta_{ij}Q_j`$. Density and limits to cell vectors give entrywise nonnegativity. Moreover

```math
 T=D\mathrm{diag}(D^T m)^{-1}D^T .
```

By (7) the norm test used after (4) holds now in reverse, giving $D^T L D\preceq\mathrm{diag}(D^T m)$. Limits to cells give exactly (4), proving the theorem.

Consequently a zero source with $s\le r$ or with a regular pair cannot help any partner. This also applies if regularity holds after grouping some finite number of independent copies, by using (3) on both grouped sources. Mergen's theorem covers channel rank at most two even for dependent slices. The present argument covers arbitrarily high ranks under the stated hypotheses. It does not replace the number of distinct posteriors by the dimension of their span in (4).

### One additional posterior

Here is a further necessary condition at $s=r+1$. Put

```math
 a_*=\mathrm{rank}[M_1\ \cdots\ M_s],\qquad
 b_*=\mathrm{rank}[M_1^T\ \cdots\ M_s^T].
```

For a factor in a superactivating pair with $s=r+1$, necessarily

```math
 \min(a_*,b_*)=r,\qquad \max(a_*,b_*)\le r+1 .
```

First, if $U$ is never injective on positive $v$, (6) gives $\mathrm{col}U(v)=\mathrm{col}P$ there, hence $`a_*=r`$. Similarly for $V$, and the theorem excludes simultaneous generic injectivity.

To see the second bound, suppose $`a_*>r+1`$. Then $U$ is injective on a dense open set. Quotient its target by $\mathrm{col}P$ using the projection $\pi$. The linear space $`\{\pi U(v)\}`$ has rank at most one per matrix by (6) on positive $v$, and hence on all $v$ by polynomial continuation. Its total image spans dimension greater than one. Consequently it has a common kernel hyperplane $S$ in the domain. Indeed two rank-one matrices with independent image lines must have proportional row vectors or their sum has rank two. Every other nonzero member can be compared with at least one of these two. Thus for every positive $v$ with $U$ injective the preimage of $\mathrm{col}P$ is the same $S$, of dimension $r$.

For clarity, the fixed preimage suffices even without injectivity of $V$. At such $v$ write $P=U Z$ uniquely, so that $\mathrm{col}Z=S$, and fix any $`u>0`$. In (5) the variable $U^T f$ is free. Choosing it equal to $-V^T g$ on each tensor power (with the corresponding tensor maps and arbitrary block $g$) gives nonnegative symmetric parts for all powers of $V Z$. The complex-vector argument above makes $V Z$ symmetric positive semidefinite. Choosing $U^T f=2L Zg-V^T g$ in (5) gives

```math
 V Z\succeq Z^T L Z .
```

Hence $V Z$ has rank $r$, with kernel $\ker Z=\ker P$, and $V S=\mathrm{col}P^T$. For a basis matrix $B$ of $S$, write $Z=B Z_0$. Symmetry and rank imply $V Z=(V B)R(V B)^T$ for some positive definite $R$. Cancelling $V B$ gives $Z_0=R(V B)^T$. The inequality just obtained gives $R\succeq R B^T L B R$, equivalently $B R B^T\preceq L^{-1}$ by the operator norm test. Thus $P=U B R B^T V^T$ with both $U B,V B$ of rank $r$. The proof from (8) applies unchanged to this fixed $S$, yielding (4) and ruling out activation. Exchanging the parties deals with $`b_*>r+1`$.

### Dependent slices and a convexity extension

Let $d$ be the dimension of the slice span, possibly smaller than $s$. Equation (6) implies $r\le d$ at zero key. There is another sufficient hypothesis for nonactivation at zero key. Take a basis $F_i$ of that span, write $`M_e=\sum_{i=1}^d W_{ie}F_i`$, and suppose the two matrices $`[F_i v]_i,[F_i^T u]_i`$ have full column rank at some positive pair. Suppose also that the closure of the set

```math
 \left\{\frac{(u^TM_e v)_e}{u^TPv}\ :\ u,v>0\right\}
```

is convex. Then a zero-key source again has a less-noisy separator.

Indeed use the basis matrices in place of the original slices in the linear maps in (5). The squared norm on their summed output vector now uses the positive definite metric
$K_m=W\mathrm{diag}(m)^{-1}W^T$, $`m_e=u^T M_e v`$. This metric tensorizes at product weights. Accordingly the proof of (7) uses $`C=K_m^{-1/2}T K_m^{-1/2}`$, with $T$ now of size $d$, and gives $0\preceq T\preceq K_m$. The role of $\mathbf1$ as coefficient vector for $P$ in this basis is taken by $W\mathbf1$. The same fixed-space and diagonalization argument gives rank-one nonnegative slices $`N_j=\sum_i D_{ij} F_i`$ summing to $P$, and

```math
 D\mathrm{diag}((u^TN_jv)_j)^{-1}D^T
 \preceq W\mathrm{diag}((u^TM_e v)_e)^{-1}W^T .
```

This holds first for regular pairs and then for all positive $u,v$ by continuity. The normalized masses on the right determine the normalized masses on the left linearly since $W$ has full row rank. The assumed convex closure contains every cell channel law by taking limits, hence contains their convex hull. So the last inequality passes to every strictly positive input prior, where the denominators are positive. Applying the quadratic form to the basis output direction $`(\sum_{ab} h_{ab} F_i(a,b)/P(a,b))_i`$ on the support gives (2), as required.

In particular for $d=r$ both rank conditions here follow from (6). For $d\le2$ the convexity condition is automatic by connectedness in an affine space of dimension at most one. The only remaining case at $d\le2$ is $r=1$, when a constant separator works. Thus the argument also recovers the nonactivation part of Mergen's rank-two result.

### Example for the matrix tests

 Let $\ell_j$ be the columns of the three-by-three matrix $I+5\mathbf1\mathbf1^T$, let $`N_j=\ell_j\ell_j^T`$, $`P=\sum_j N_j`$ and $`M_e=(8P-15N_e)/9`$, all with a common final normalization by $768$. Then $D=-3I/5+8\mathbf1\mathbf1^T/15$ satisfies (4). For instance, before normalization each $N_j$ entry is at least 25 and each $M_e$ entry is positive and at most $(8\cdot86-15\cdot25)/9$. The difference in (4) kills $\mathbf1$, and on its orthogonal complement the negative term in its quadratic form is bounded by $9/25$ times that upper bound. The three columns $M_e\mathbf1$ are independent by the invertible change of basis from $N_j\mathbf1$. There is no degradation separator. By invertible congruence, the only nonnegative rank-one rays in the slice span are the three $N_j$ rays. Grouping any separator on those rays must reproduce the unique $D$, which has negative diagonal. This is a checkable illustration of rank three.

## 3. The symmetric candidate is distillable on its own

References in this and the next section are to [Prettico and Acín, publisher PDF](https://www.rintonpress.com/xxqic13/qic-13-34/0245-0265.pdf) ([DOI](https://doi.org/10.26421/QIC13.3-4-6), [arXiv](https://arxiv.org/abs/1203.1445)), abbreviated PA. Let Alice hold $(i,j)$ and Bob $(k,l)$, all trits. Use $q\in[0,1]$ for the parameter, and denote the source by $Q_q$.

### Specifying the classical distribution

The per-cell honest probabilities in PA Eq. (8) (Eq. (7) on arXiv) are

```math
\begin{array}{c|cc}
 &j=l& j\ne l\\\hline
 i=k&a=(1-q)/72& c=(1-q)/48\\
 i\ne k&b=(1+7q)/144&d=(1-q)/96 .
\end{array} \tag{9}
```

Indeed the diagonal elements of the normalized antisymmetric and symmetric projectors are $`(1-\delta_{ik})/6,(1+\delta_{ik})/12`$. Those of the maximally entangled projector and its normalized complement are $`\delta_{jl}/3,(1-\delta_{jl}/3)/8`$. Multiply the first pair of corresponding terms with weight $q$ and the second with weight $1-q$. PA Tables 3 and 4 agree with (9). The text after Table B.1 (arXiv Table 5) interchanges the weights of $`*`$ and $+$. Taken literally its total would be $1+3(1-q)/16$ instead of one. I use (9) throughout.

Here is the needed Eve channel from those tables, retaining her entire outcome. She knows the unordered pair $`\{i,k\}`$ including repetitions, and whether $j=l$. For $j\ne l$ she knows $(j,l)$ and learns nothing about the orientation of a distinct first pair. Duplicate equiprobable labels can be merged. For $j=l$ and $i=k$ she guesses $j$ with probabilities $2/3,1/6,1/6$, putting the first on the true trit. For $j=l,\ i\ne k$ she guesses the orientation and $j$. For correct orientation her masses are $`P_G,P_L,P_L`$, for reversed orientation $`P_B,P_H,P_H`$, again listing the true trit first. With $\alpha^2=8q/(1+7q)$, $\gamma^2=(1-q)/(2(1+7q))$, taking nonnegative roots, the four quantities are

```math
 (P_G,P_L,P_B,P_H)=
 ((\alpha+2\gamma)^2,(\alpha-\gamma)^2,(\alpha-2\gamma)^2,(\alpha+\gamma)^2)/6 .
```

Table 3 lists a fixed orientation. The reversed assignment used here also follows from Table 4 and the matching rule. For each unordered distinct pair, Table 4 mixes the two orientations with the Werner weights $`(1-\delta_Z,\delta_Z)`$ and their reversal. These two rows are invertible as a mixing matrix for any interior Werner parameter with $`0<\delta_Z<1/2`$, and the displayed mixtures give precisely the swapped assignments. The formulas for the remaining true trit follow by relabelling second trits in the symmetric construction.

### The positive-rate filter

Keep $`j,l\in\{0,1\}`$, **without disclosing or selecting on the first trits**. This differs from PA Table 3, which fixes $i=0,k=1$. For a distinct first pair the two orientations are equally weighted. Thus after summing them the orientation of Eve's guess is uniform independent of her trit guess, whose probabilities are

```math
 (u,v,v),\qquad u=P_G+P_B=\frac{4+12q}{6(1+7q)},\qquad
 v=P_L+P_H=\frac{1+15q}{6(1+7q)} .
```

This averaging is in the distribution of Eve's actual record. It does not throw away any of her information. Put $F=2\sqrt{uv}+v$. The affinity for the repeated first pair is $5/6$. Consequently (1) is precisely

```math
 3a\cdot 5/6+6bF>3c+6d .
```

The difference is

```math
 \frac{\sqrt{(1+3q)(1+15q)}-3+7q}{36}.
```

It is positive exactly for $`q>q_+=(15-\sqrt{217})/2\approx0.13454007`$, by monotonicity and squaring at the root. At $q=1/5$ the two sides are

```math
 \frac{5+2\sqrt{10}}{90} > \frac{1}{10}.
```

In particular PA's joint protocol on the highlighted $q=1/5$ line cannot witness superactivation, irrespective of the Werner source. The proposal's comparison at $p\simeq0.51363$ is a comparison of specific protocols.

### Explicit rate at $q=1/5$

In fact $`K(Q_{1/5})>0.0014`$ bits per original sample. Alice publicly chooses uniformly one of the two size-two subsets of the trit alphabet containing $j$. Bob accepts if $l$ belongs to it. Relabel the two symbols in increasing order. Since the unfiltered second-pair table has diagonal $2/15$ and off-diagonal $1/10$, the yield is $7/10$. Conditional on the public pair and acceptance, Alice's bit is fair and the independent disagreement bit has odds $3:4$.

Pair the retained samples. Alice announces the XOR of her two bits and Bob announces whether his XOR agrees. On success keep the first bits, so the two disagreement bits must be equal. Pool survivors before the next round. After four rounds each survivor comes from $16$ accepted raw bits. Write $D_n=4^n+3^n$. The yield per original sample and final error are

```math
 Y=\frac7{10}\prod_{n\in\{1,2,4,8\}}\frac{D_{2n}}{2D_n^2},
 \qquad e=\frac{3^{16}}{D_{16}}.
```

Indeed at size $n$ the error odds are $3^n:4^n$, success squares the odds and occurs with probability $`D_{2n}/D_n^2`$. In each of the fixed number of rounds one can keep a deterministic number just below the expected count. Conditional on the flags, the retained blocks are independent with the success law, and rejected blocks reveal nothing further about them. The public XORs determine all underlying Alice bits relative to the first. They are independent of the first bit and all the disagreement bits.

On final agreement all underlying bits agreed. Given Alice's raw bit zero and agreement, the likelihood ratio of the Eve record under zero versus one takes values $4,1/4,8/5,5/8,1$ with probabilities $(4,1,8,5,6)/24$. These follow from the repeated and distinct first pairs, with conditional weights $1/4,3/4$ respectively. For bit one the ratios are inverted in distribution. The relative XORs simply swap the interpretation of zero and one on known positions. Thus with

```math
 w_{ij}=[X^i Z^j](4X+X^{-1}+8Z+5Z^{-1}+6)^{16}
```

the entropy of the final bit given Eve, public values and agreement is

```math
 H_*=\sum_{w_{ij}>0}\frac{w_{ij}}{24^{16}}
       \log_2\left(1+\frac{w_{-i,-j}}{w_{ij}}\right).
```

Indeed each grouped event has constant likelihood ratio $4^i(8/5)^j$ and the alternative bit reverses both exponents. The two bit-conditioned contributions to the entropy coincide by symmetry. For a lower bound, condition also on the final agreement indicator in the entropy calculation. This indicator is never transmitted. Eve's conditional entropy is at least $`(1-e)H_*`$, while Bob needs at most $h_2(e)$ bits of reconciliation per survivor. The verifier bounds $`H_*>0.30423`$, $`h_2(e)<0.08029`$ and
$`Y[(1-e)H_*-h_2(e)]>0.0014`$. It bounds logarithms after extracting powers of two by the positive series $\ln y=2\sum_{j\ge0} z^{2j+1}/(2j+1)$, $z=(y-1)/(y+1)$, $1\le y\le2$, with tails bounded by the first omitted term divided by $1-z^2$. Section 1 gives the claimed rate.

### Exact separator boundary for $Q_q$

Both a degradation separator and a less-noisy separator exist exactly for

```math
 0\le q\le q_-=\frac{2\sqrt{13}-7}{3}\simeq0.07037 . \tag{10}
```

The relevant inequality is $d\ge b F$, equivalent to $2-6q\ge\sqrt{(1+3q)(1+15q)}$, which gives (10).

To prove sufficiency, on $j=l$ erase orientation from the guess. For distinct $i,k$ keep the resulting trit guess as a label of a common group. For equal $i,k$, use this same group with probability $b/a\le1$, randomizing the guess further to have probabilities $u,v,v$. This is possible by mixing the original guess with a uniform trit since $1/3\le u\le2/3$. Otherwise keep a separate label for $i=k$ and the original guess. Write $w_t(j)$ for the probability of guess $t$ given $j$ with law $u,v,v$, and $w'_t(j)$ for the law with correct probability $2/3$.

Complete these diagonal contributions to product slices on all cells by assigning the following masses to their labels,

```math
 b\sqrt{w_t(j) w_t(l)},\qquad
 \mathbf1_{\{i=k=h\}}(a-b)\sqrt{w'_t(j)w'_t(l)}
 \quad (h=0,1,2).
```

These are nonnegative outer products on $(i,j),(k,l)$. When $j\ne l$ they use $bF$ per first pair and an extra $(a-b)5/6$ for equal first trits. The residual at each fixed ordered $j\ne l$ is constant $d-bF\ge0$ plus a diagonal extra $c-d-(a-b)5/6\ge0$, by (9). Give each constant rectangle and each extra singleton its own label. Eve can perform this splitting since for $j\ne l$ every assignment depends only on the ordered second pair and unordered first pair. This constructs the degradation.

For necessity only $`q_-<q\le q_+`$ needs consideration, by (3) and the positive-rate filter. Here $`1/17<q<1/5`$, so all four orientation masses are strictly positive. Fix $i\ne k$. All six inputs $((i,j),(k,j))$ and their reversals of the first pair have the same Eve support. A dominated separator has the same support across these inputs too, by (2). For any of its labels present there write the rank-one slice as $`s_{ij}t_{kl}`$. All indicated entries of the factors are positive. For $j\ne l$ the two orientations give identical Eve laws and equal honest masses, so

```math
 s_{ij}t_{kl}=s_{kj}t_{il},\qquad
 s_{ij}/s_{kj}=t_{il}/t_{kl}.
```

Since there are three trits, all these ratios are the same constant. Thus for each label the two orientations have equal mass even for $j=l$, also true for labels absent there.

Now compare the two input mixtures using $j=l=0$ and $j=l=1$, each uniform on the two orientations. Eve's affinity is $F$. The separator's output laws are exactly those for the single orientation $i,k$. Their affinity is at most $d/b$, since for each rank-one slice the geometric mean on the two diagonal cells equals that on the two crossed cells, whose sums are each $d$. Cauchy–Schwarz and normalization by $b$ give the bound. Affinity comparison forces $F\le d/b$, a contradiction. This proves (10). The interval $`q_-<q\le q_+`$ remains undecided here for the actual key rate.

### A sharp restriction on the entire PA matching step

There is also an obstruction for the proposed protocol even when the Werner input is replaced by **any zero-key partner**. Let the partner supply trits $I,K$ to the parties and observation $Z$ to Eve. Independently sample $Q_q$. Publicly test $I=i,\ K=k$ locally, keep joint successes, and retain just $j,l$ on the honest sides, as in PA Eq. (14) on arXiv. Keep both Eve records. If $q\le q_+$, the resulting **three-by-three** source has a degradation separator whenever success has positive probability. Thus no amount of subsequent discussion on independent copies of that retained source suffices, even if the final binary projection is changed or omitted. The partner trits can include local processing of a fixed block of any zero-key source, with all preliminary public information included in $Z$. A positive-key processed source would otherwise imply positive key for the original by composition.

To prove this, put $T_{ik}(z)=\Pr(I=i,K=k,Z=z)$, $`T_{ik}=\sum_z T_{ik}(z)`$ and $`D_0=\sum_i T_{ii}`$. For any $`i<k`$, failure of (1) on the two reversed partner cells gives

```math
 \sum_z\sqrt{T_{ik}(z)T_{ki}(z)}\le\sqrt{T_{ii}T_{kk}}. \tag{15}
```

For each distinct pair and $z$ write $`x=T_{ik}(z), y=T_{ki}(z)`$, skipping $x+y=0$. Put $h=(x-y)/(x+y)$ and $\tau=2\sqrt{xy}/(x+y)=\sqrt{1-h^2}$.

Use masses before normalizing by success. Each ordered off-diagonal $j,l$ has mass
$`C_0=cD_0+d\sum_{i<k,z}(x+y)`$, and Eve knows this ordered pair there. Consider the affinity of the two diagonal Eve records for any distinct trit values. The repeated first pairs contribute $5aD_0/6$. The contribution for $`i<k,z`$ is $b(x+y) f(h)$ with

```math
 f(h)=v+2\sqrt{uv}\,\mathrm{Aff}\left(
    \left(\frac{1+hA}{2},\frac{1-hA}{2}\right),
    \left(\frac{1-hB}{2},\frac{1+hB}{2}\right)\right),
\quad A=\frac{P_G-P_B}{u},\quad B=\frac{P_H-P_L}{v}.
```

Indeed, for the two competing trit guesses the conditional orientation laws are those two binary laws, exchanged when the true trit is exchanged. The third guess has identical masses. In particular $f\le F$.

For $q\le q_-$, $bF\le d$ already suffices. For $`q_-<q\le q_+`$ we claim

```math
 f(h)\le d/b+(F-d/b)\tau . \tag{16}
```

For probability vectors the square of total variation is at most $2(1-\mathrm{Aff})$ by Cauchy–Schwarz on the difference and sum of the square roots. Here total variation equals $|h|(A+B)/2$. Therefore

```math
 F-f(h)\ge\sqrt{uv}(A+B)^2 h^2/4
 \ge\sqrt{uv}(A+B)^2(1-\tau)/4 .
```

The coefficient is at least $F-d/b$ in the required interval. The following rational bounds give details. Put $t=\alpha/\gamma=4\sqrt{q/(1-q)}$, so $`1<t<79/50`$, and

```math
 A=\frac{4t}{t^2+4},\quad B=\frac{2t}{t^2+1},\quad
 u=\frac{t^2+4}{3(t^2+2)},\quad v=\frac{1-u}{2},\quad d/b=\frac3{t^2+2}.
```

Here $A,v$ increase and $B,d/b$ decrease. Also $12/25\le u\le5/9$, hence $7/20\le\sqrt{uv}\le\sqrt{1/8}$ by concavity of $u(1-u)$. For each row $[s,t_1]$ in the table, bound the coefficient below by $(7/80)(A(s)+B(t_1))^2$ and $F-d/b$ above by $`v(t_1)+708/1000-3/(t_1^2+2)`$.

| Interval | Lower bound exceeds | Upper bound is below |
|---|---|---|
| $[1,3/2]$ | $259/1000$ | $258/1000$ |
| $[3/2,79/50]$ | $302/1000$ | $301/1000$ |

This proves (16). Consequently the excess of diagonal affinity over $C_0$ is at most

```math
 (5a/6-c)D_0+2(bF-d)\sum_{i<k,z}\sqrt{xy}
 \ \le\ [5a/6-c+2(bF-d)]D_0\ \le 0 .
```

The middle step uses (15) and $`\sum_{i<k}\sqrt{T_{ii}T_{kk}}\le D_0`$. The final step is exactly the failure of the single-source filter for $q\le q_+$. This display is for $`q>q_-`$, with the smaller parameters handled directly above.

To obtain the separator, for each diagonal Eve label $e$ with diagonal masses $m_j(e)$, complete the slice by assigning $`\sqrt{m_j(e)m_l(e)}`$ on each $j\ne l$. These slices are outer products. The affinity bound guarantees enough off-diagonal mass for every ordered pair, and Eve can split it accordingly because she recognizes the off-diagonals and knows their ordered values. Give any remainder singleton labels. This is a degradation. Conversely, above $q_+$, independent uniform trits $I,K$ with constant $Z$ reproduce the positive-rate filter after matching. Thus the endpoint for this restricted procedure is sharp. The proof does not cover protocols retaining additional honest registers or jointly processing multiple samples before this reduction.


## 4. Sharp separator bounds for the Werner candidate

Take $`0\le p<1`$ in PA Table 1. In units of the honest diagonal cell mass $(1-p)/6$, the honest table has diagonal 1 and off-diagonal

```math
 R=\frac{1+p}{2(1-p)},\qquad p=\frac{2R-1}{2R+1}.
```

Eve knows the unordered pair, and for distinct trits observes its orientation through a binary symmetric channel of crossover $\delta$. If $0\le p\le1/3$, then $R\le1$. All off-diagonal cells can be assigned to a common label, with mass $R$ from each diagonal cell added to it, leaving singleton remainders. This is a degradation separator. Henceforth $`1/3<p<1`$, so $`R>1`$. By the formula in Table 1,

```math
 2\sqrt{\delta(1-\delta)}=\frac{R-1}{R},\qquad C=\frac{R}{R-1}.
```

We may assume $\delta\le1/2$. Both output orientations occur for either input orientation.

The endpoints are as follows. The tests include equality.

| Certificate | Exact criterion | Range or last $p$ passing |
|---|---|---|
| Degradation | $R(2R-1)\le C^2$ | $0.570720298\ldots$ |
| Less-noisy separator | $G(R)\le C^2$, defined below | $0.580362669\ldots$ |
| Positive key by the two reversed singleton cells | $`R>2`$ | all $`p>3/5`$ in this range |

In particular any possible Werner member of a strictly activating pair would have to lie in $(0.580362669\ldots,3/5]$. PA describe their intrinsic-information optimization as conjectural. The first line disproves its proposed zero threshold. The second line gives zero key and (3) throughout its range. Beyond the second endpoint the impossibility result below is about the certificate. The third line follows from (1), whose sides in the chosen units are $R-1$ and $1$.

### Reduction to three weights and three real numbers

Because Eve identifies the unordered pair, domination on each binary orientation channel separately is sufficient and necessary. For sufficiency include the pair as an auxiliary output alongside the proposed separator label, use the chain rule conditional on it, and then forget it. A degradation likewise can be chosen separately on each pair. On singleton pairs nothing needs checking.

In any dominated rank-one decomposition the supports of each slice on its two indices coincide. Indeed for every pair of distinct indices a positive entry forces a positive transposed entry by (2). For a nonzero rectangle this forces the same row and column support. Thus each slice has the form

```math
 N_{ik}=w_i w_k \exp(t_i-t_k),\qquad w_i\ge0,\quad t_i\in\mathbb R ,
```

by taking geometric means and half log ratios of the two factors, with arbitrary $t_i$ at zeros. Here $\exp$ uses natural units. For this slice put

```math
 c_{ik}=\cosh(t_i-t_k),\quad D_0=\sum_i w_i^2,\quad
 L_1=\sum_{i<k}w_iw_k c_{ik},\quad L_3=\sum_{i<k}w_iw_k c_{ik}^3 .
```

Summing over labels gives $`\sum D_0=3,\ \sum L_1=3R`$.

Conversely, any single slice with $`L_1/D_0=R`$ gives a decomposition by averaging all six simultaneous permutations of the trits and the two signs of $t$, retaining the choice as part of the label, and scaling by $3/D_0$. The diagonal averages to 1 and each off-diagonal to $R$.

### Degradation

For two conditional label laws $a,b$, simulation from the binary symmetric channel is possible exactly when the ratio $`a_j/b_j`$ lies between $\delta/(1-\delta)$ and its reciprocal on their common support. This follows by inverting the two-by-two channel and checking nonnegativity. For a slice this is $c_{ik}\le C$ whenever $`w_i w_k>0`$. Translate all active $t_i$ into $[0,\mathrm{arcosh} C]$. For fixed weights $L_1$ is convex in each $t_i$, so it is maximized at endpoints. With three points the off-diagonal cosines are then $1,C,C$ up to permutation, or all one. The largest eigenvalue of a symmetric zero-diagonal matrix with off-diagonal entries $A,B,B\ge0$, $A\le B$, is

```math
 \lambda(A,B)=\frac{A+\sqrt{A^2+8B^2}}2 ,
```

as follows on vectors $(1,1,z)$ with the first two indices joined by $A$. Thus $`2L_1/D_0\le\lambda(1,C)`$. Summing gives $R(2R-1)\le C^2$. Conversely, choose $x=\sqrt{R(2R-1)}\le C$, use $t=(0,0,\mathrm{arcosh} x)$, and take $w=(1,1,2x/\lambda(1,x))$. Equality at $x$ yields $`L_1/D_0=R`$, giving a degradation by the construction above.

### Less-noisy comparison on each pair

For conditional label laws $a,b$ on an ordered pair and its reversal, let $`m_j=(a_j+b_j)/2,\ z_j=(a_j-b_j)/(a_j+b_j)`$, dropping zero masses. Then $`|z_j|<1`$ and $`1/(1-z_j^2)=c_{ik,j}^2`$ for label $j$. Parametrize the binary prior by $((1+h)/2,(1-h)/2)$. Its Fisher expression in (2) for the proposed channel is $`\sum_j m_j z_j^2/(1+h z_j)`$. For Eve it is $\eta^2/(1-h^2\eta^2)$, where $\eta=1-2\delta$. Averaging the two endpoint tests at $h=\pm1$ gives the necessary condition

```math
 \sum_j m_j c_{ik,j}^2\le C^2. \tag{11}
```

For sign-symmetric $z_j$ under $m_j$, this is also sufficient. The Fisher expression then equals the average of $T/(1+(1-h^2)T)$ with $`T=z_j^2/(1-z_j^2)`$. This function is increasing and concave on $T\ge0$, so Jensen and (11) bound it by Eve's expression at every prior. In our units $`m_j=w_{i,j} w_{k,j} c_{ik,j}/R`$. Summing (11) gives

```math
 \sum_{\rm labels} L_3\le 3R C^2 . \tag{12}
```

For the permutation and sign construction from a single slice, all pairs give the same left side of (11), namely $`L_3/L_1`$, and the signs are symmetric. It remains to minimize this cost, allowing even mixtures of different slices.

### The sharp three-point inequality

For $x\ge1$ put $A=3x^2-1,\ B=2x^3$. Then every slice obeys

```math
 3x^2 L_1-L_3 \le \tfrac12\lambda(A,B)D_0 . \tag{13}
```

To prove this, write $a,b,c$ temporarily for its three hyperbolic cosines, and $S=a+b+c$. The hyperbolic addition law gives $a^2+b^2+c^2=1+2abc$. Expansion using that identity yields

```math
 4(a^3+b^3+c^3-1)-(S-1)^3=6(S+1)(a-1)(b-1)(c-1)\ge0 .
```

For $k(y)=3x^2y-y^3$ this gives

```math
 k(a)+k(b)+k(c)\le k(1)+2k((S-1)/2)\le A+2B ,
```

since $k$ is maximized at $x$ on $`[1,\infty)`$. Replace negative $k$'s by zero, which can only increase the quadratic form for $w\ge0$. The sum bound still holds since in that case at most two positive entries remain, each at most $B$.

Here is the spectral step explicitly. For the three resulting entries $d_i\in[0,B]$, the zero-diagonal symmetric matrix has characteristic polynomial
$`t^3-t\sum d_i^2-2d_1d_2d_3`$.
At $\lambda=\lambda(A,B)\ge B$, the expression
$`\lambda\sum d_i^2+2d_1d_2d_3`$
is increasing in each coordinate, so fill to a sum of $2B+A$. Moving mass from a smaller positive entry to a larger entry below $B$ can only increase it, since the difference of the two partial derivatives in the direction of transfer is $`2(d_{\rm larger}-d_{\rm smaller})(\lambda-d_{\rm third})\ge0`$. Filling or emptying one coordinate at each transfer ends at $B,B,A$ up to ordering. There the expression is $\lambda^3$. Hence the polynomial is nonnegative at $\lambda$ and strictly increasing above it, since $\sum d_i^2\le3B^2$. This proves (13) by the Rayleigh quotient.

Equality in (13) is achieved at

```math
 z=\frac{2B}{\lambda(A,B)},\quad
 w=(1,1,z),\qquad t=(0,0,\mathrm{arcosh} x).
```

Define

```math
 R(x)=\frac{1+2zx}{2+z^2},\qquad
 H(x)=\frac{1+2zx^3}{2+z^2},\qquad G(R(x))=\frac{H(x)}{R(x)} . \tag{14}
```

These are respectively $`L_1/D_0,L_3/D_0,L_3/L_1`$ for that extremizer. The parametrization is unique. For $`1\le x_1<x_2`$, evaluating each supporting inequality (13) on the other extremizer gives

```math
 3x_1^2(R_2-R_1)<H_2-H_1<3x_2^2(R_2-R_1).
```

Strictness follows by varying just the common crossing cosine of the other extremizer to $x_i$ at fixed positive weights, which strictly increases the objective at $x_i$. Thus $R$ increases strictly, and so does $G$ since $`H_1/R_1\le x_1^2`$. They are continuous from 1 to infinity, using $z\to\sqrt2$.

For a given $R$, choose its $x$ in (14). Summing (13) over any decomposition gives $\sum L_3\ge3H(x)$, with equality for the permutation and sign construction. By (12) and sufficiency of (11) on this construction, the exact test is $G(R)\le C^2$. The increasing left sides in both endpoint tests meet the decreasing $C^2$ just once. The accompanying verifier encloses each crossing by rational inequalities.

As a rational example inside the gap, take $`\exp(t_3)=43/10,\ t_1=t_2=0,\ w=(1,1,8/7)`$ indexing the three trits by $1,2,3$ here. This need not be an extremizer. It gives $R=65107/34830$, $p=23846/41261$ and $`L_3/L_1<C^2<R(2R-1)`$. Thus the twelve permuted and sign-reversed slices give a less-noisy certificate where no degradation certificate exists.

## 5. What is still open

The two PA families can only supply a superactivating pair in the rectangle

```math
 p_{\rm ln}<p\le3/5,\qquad q_-<q\le q_+ .
```

The endpoint $p=1$ is also positive by the reversed cells of (1) using the original unscaled probabilities. No claim of activation in this rectangle follows from failure of the two tests. In particular the original $q=1/5$ line lies outside it. Even within it, the PA matching step followed by arbitrary processing of the retained second trits cannot witness strict activation.

For general sources (6) alone does not give both surjections needed to extract $T$. When both factors fail regularity, neither the existence of the two individual zero rates with a positive product nor a general closure theorem is established here. The [problem catalogue](https://qiqc-op.com/problem/op_2778126c209a3d49/) and proposal distinguish that strict question from failure of particular protocols. I make no priority claim beyond the comparisons with the cited results.

### Verification scope

Run `python3 -B verify_all.py` in this directory. The standard-library checks use integer and rational arithmetic. They check concrete slice and channel data, a signed rank-three example, the symmetric-source filter and boundary identities, the Werner inequalities and extremizers, and rational enclosures of the thresholds. They include intentionally invalid controls. The checks also cover the bounds used in the matching argument. The proofs above handle arbitrary blocklengths, all priors and the continuous optimizations.

