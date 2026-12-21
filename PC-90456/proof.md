# An efficient estimator for the Bremner–Montanaro–Shepherd parameters

## Result and scope

Let $f$ be uniform over multilinear polynomials over $\mathbb F_2$ in $n\ge3$ bits with independent coefficients of degrees one through three and zero constant coefficient. Put

```math
 N=2^n,\quad D(n)=n+\binom n2+\binom n3,\quad
 G(f)=N^{-1/2}\sum_x(-1)^{f(x)},\quad X(f)=G(f)^2.
```

The requested output estimates $Q(f)=\mathrm{ngap}(f)^2=X(f)/N$.
A scaled answer $c$ means returning $c/N$. For $`0<a<1`$ and $c\ge0$ it succeeds exactly when

```math
 X\in I_a(c)=\left[\frac{c}{1+a},\frac{c}{1-a}\right].
```

This includes $`I_a(0)=\{0\}`$. A negative output can never help.

**The canonical estimation task is in deterministic polynomial time.** Section 1 gives a single explicit algorithm for every $n$, with relative error at most $1/4$ on at least $`3/56>1/24`$ of the inputs. This holds even conditional on **each** fixed cubic part. The algorithm uses no coins. It needs only second and fourth moments.

For a wider range let $Z$ be standard normal, let $\Phi$ be its cumulative distribution function and define

```math
 c_a=\frac{1-a^2}{2a}\log\frac{1+a}{1-a},\qquad
 B(a)=2\left(\Phi\!\left(\sqrt{\frac{c_a}{1-a}}\right)
             -\Phi\!\left(\sqrt{\frac{c_a}{1+a}}\right)\right).
```

Sections 2–3 prove the following statements.

* Every $`0<b<B(a)`$ admits a deterministic polynomial-time estimator. With the allowed $a+o(1)$ the endpoint $b=B(a)$ is included whenever $a$ is computable, more generally whenever $c_a$ is a limit of a computable rational sequence.
* $B(a)$ is the exact limiting optimum among answers depending only on $n$, even allowing independent randomization. At $a=1/4$, $B(a)$ lies in $(0.12293760,0.12293761)$. Even the answer $1/N$ has limiting success in $(0.12288029,0.12288030)$.
* Any reduction of the type in the question for these easy pairs implies $\#\mathrm P\subseteq\mathrm{FP}$ for deterministic polynomial-time reductions, or $\#\mathrm P\subseteq\mathrm{FBPP}^{\mathrm{NP}}$ for the randomized reductions with an NP oracle. Simply substitute the estimator. This is an unconditional algorithmic negative answer under the [proposal's criterion](https://github.com/OpenRSI-Foundation/physics-commons/issues/3601). Excluding such hardness as a matter of logic would require a complexity separation.

Section 4 explains how the same limiting law raises the success guarantee from a hypothetical sampler at the original error budget to over $66.28\%$. Sections 5–7 give restricted lower bounds above $B(a)$. In particular, even unlimited computation on a fixed linear observation of the coefficients with $\omega(n^2)$ missing dimensions cannot beat $B(a)$ by a constant. We give sharp limits for both fixed linear observations and adaptive individual bit queries in successive ranges of orders $n^2$ and $n$, and a separate bound for low-degree tests.

**Open scope.** We do not classify unrestricted polynomial-time estimation for $`B(a)<b<1`$. Section 8 rules out universal deterministic Turing hardness for every $`b<1`$ unless $\#\mathrm P\subseteq\mathrm{FP}$, even with zero estimation error on the good set. Section 9 discusses the known worst-case endpoint $b=1$ and oracle quantifiers. We give no worst-to-uniform reduction in the interior. The estimator need not recognize the inputs on which it succeeds, as in the [parameterized statement](https://qiqc-op.com/problem/op_406a00f7c5a9398c/).

## 1. A finite guarantee, including every fixed cubic part

### 1.1. Two moments

Fix any homogeneous cubic part $C$. Draw the lower coefficients uniformly. Then

```math
 \mathbb E[X\mid C]=1,\qquad \mathbb E[X^2\mid C]=3-2/N. \tag{1}
```

Averaging a product of two signs over the linear coefficients forces the two arguments to agree. For four signs, their arguments must sum to zero. Write them as $w,w+u,w+v,w+u+v$. The quadratic coefficients force $`u_i v_j+u_j v_i=0`$ for every $`i<j`$. Thus $u,v$ are dependent, so the arguments pair up. Every paired tuple contributes one, including its cubic signs. There are $3N^2-2N$ such tuples by inclusion and exclusion. This is the moment calculation behind [BMS, Appendix F, Lemma 12](https://arxiv.org/abs/1504.07999v2).

### 1.2. Obtaining a uniform label independent of the answer

Translation acts by $T_t f(x)=f(x+t)+f(t)$. It is an involution preserving $C$, the zero constant term and $X$. Writing $\beta$ for the quadratic coefficient vector, its action on $\beta$ is addition of $Lt$, where

```math
 (Lt)_{ij}=\sum_{\ell\notin\{i,j\}}\alpha_{\{i,j,\ell\}} t_\ell.
```

This follows by expanding each monomial. The matrix $L$ depends only on $C$.

If $r=\mathrm{rank}L\ge4$, select the first four linearly independent rows in a fixed order. Read the corresponding four bits of $\beta$ as an integer $J$ from 0 to 15. Conditional on $C$ and **any occurring value of $X$**, $J$ is uniform. Indeed every prescribed four-bit change is induced by some $t$, and $T_t$ bijects the corresponding subsets of this same level set. This argument matters because using arbitrary input bits as coins would require a justification of independence.

For $`r<4`$ compute $Q$ exactly. Take a basis of $\ker L$ and complete it to a basis of the input space. In these new coordinates the polynomial contains no cubic monomial involving a kernel coordinate. In fact its difference in each such direction has degree at most one before the change of variables by the definition of $L$, and this property survives the substitution. A cubic monomial involving that coordinate would give a distinct quadratic monomial in the difference. Fix the $r$ complementary coordinates in all $2^r\le8$ ways and sum the signed quadratic gaps. To compute a quadratic gap, whenever a term $yz$ occurs write the polynomial as

```math
 yz+yA+zB+R
```

with $A,B$ affine in the remaining variables. Summing both bits gives $2(-1)^{R+AB}$ pointwise. Reduce squares by $`x_i^2=x_i`$ and iterate. A final affine sign sum vanishes if its linear part is nonzero and otherwise equals the signed number of assignments. The substitutions, linear algebra and integer operations all have polynomial cost.

### 1.3. The output rule and its certificate

For $r\ge4$ partition the 16 labels in order into eight blocks of sizes

```math
 (w_0,\ldots,w_7)=(3,3,3,2,2,1,1,1).
```

For block $j$ use $u_j=6(3/5)^j$ and **return $3u_j/(4N)$**. Its success interval is $`[u_{j+1},u_j]`$, using also $u_8=6(3/5)^8$.

Let $P(x)=x-x^2/6-1/10$. On $x\ge0$ one has

```math
 \sum_{j=0}^7\frac{w_j}{16}\mathbf1_{[u_{j+1},u_j]}(x)
 \ \ge\ \frac{15}{112}P(x). \tag{2}
```

Indeed $P$ is nonpositive outside $[u_8,6]$ since its vertex is at 3 and $`P(u_8),P(6)<0`$. On each interval its maximum is at the point nearest 3. The eight maxima, in order, are

```math
 1.34,\ 1.4,\ 1.2824,\ 0.916064,\ 0.57682304,\
 0.3302802944,\ 0.166875305984,\ 0.06325975015424.
```

These terminating decimals are exact and each is at most $7w_j/15$. Shared endpoints only increase the left side of (2).

By the translation argument the left side of (2) at $X$ is the conditional success probability over the input level set. Average (2) using (1) to obtain

```math
 \Pr[\text{success}\mid C]\ \ge\
 \frac{15}{112}\left(\frac25+\frac1{3N}\right)
 \ \ge\ \frac3{56}>\frac1{24}.
```

The exact branch also satisfies this bound. The rule treats a zero target according to the original inequality, and makes no lower-bound assumption on nonzero gaps. This completes the finite proof.

## 2. A moment estimate for the full uniform distribution

The unweighted fixed-moment limit used below was proved by [Dalzell, Harrow, Koh and La Placa, Theorem 8, Appendix C](https://arxiv.org/abs/1805.05224v3). We give the counting argument with bounded weights and an explicit error for later use.

For real $|v(x)|\le1$ define

```math
 G_v=N^{-1/2}\sum_x v(x)(-1)^{f(x)},\qquad
 \langle v,w\rangle=N^{-1}\sum_x v(x)w(x).
```

For $m=2k\ge2$,

```math
 \left|\mathbb E_f\prod_{i=1}^{m}G_{v_i}
 -\sum_{\pi}\prod_{\{i,j\}\in\pi}\langle v_i,v_j\rangle\right|
 \le 2^{2m^2-n}. \tag{3}
```

Here $\pi$ ranges over pair partitions. The pairing sum is the corresponding centered Gaussian moment with the indicated covariance matrix, as is seen by expanding $`\exp(\frac12\sum_{ij}t_it_j\langle v_i,v_j\rangle)`$.

Expand the product as a sum over binary $m\times n$ matrices with arguments as rows. Averaging coefficients kills a tuple unless its column span $H\subseteq\mathbb F_2^m$ satisfies

```math
 \sum_{s=1}^m u_s v_s w_s=0\quad\text{in }\mathbb F_2
 \qquad(u,v,w\in H).
```

Repetitions supply the lower-degree conditions, and trilinearity extends the column conditions to $H$. Consequently $H\subseteq H^\perp$, and $\dim H\le k$. At equality $H=H^\perp$ contains the all-ones vector because all its words have even weight. It is closed under coordinatewise products by the triple condition. Group positions having identical evaluations on $H$. The indicator of each group lies in $H$ by multiplying basis words or their complements to specify that evaluation pattern. Hence $H$ consists of all vectors constant on those groups. There are $k$ groups, each even in size, so each has size two.

In the expansion of the pairing sum each matrix is counted once per pairing of identical rows. All matrices of rank $k$ surviving the coefficient average are therefore counted exactly once. A paired matrix always survives. For rank at most $k-1$ there are at most $2^{m^2}$ possible column spaces (use padded generating lists) and at most $2^{(k-1)n}$ matrices per space. Each discrepancy is bounded by $1+(m-1)!!\le 2^{m^2}$ before normalization, proving (3).

In particular $\mathbb E X^k\to(2k-1)!!=\mathbb E Z^{2k}$. We record why moment convergence suffices here. If nonnegative $Y_j$ have these limiting moments, symmetrize $\sqrt{Y_j}$ by an independent fair sign. Its characteristic function is $\mathbb E\cos(t\sqrt{Y_j})$. Truncating before degree $2k$ costs at most $|t|^{2k}\mathbb E Y_j^k/(2k)!$, whose limit is $(t^2/2)^k/k!$. Letting $k$ grow gives the normal characteristic function. Thus $Y_j$ converges in law to $Z^2$.

For clarity, the characteristic-function step here and below can be obtained by adding independent normal noise of standard deviation $`\eta>0`$. The smoothed densities are the inverse Fourier integrals of the characteristic functions times $e^{-\eta^2t^2/2}$ by the Gaussian integral and averaging. Dominated convergence gives convergence on bounded intervals. Bounded second moments control tails, and the noise exceeds $\sqrt{\eta}$ in absolute value with probability at most $\eta$. Let $\eta\downarrow0$ at continuity points. Convergence of distribution functions to a continuous limit is uniform by bracketing with a finite grid of small limiting masses, including the tails. Left limits obey the same bound. This proves uniform convergence on closed intervals as well.

## 3. Optimizing the fraction and handling the boundary

The density of $Z^2$ is $g(x)=e^{-x/2}/\sqrt{2\pi x}$ for $`x>0`$. Write $`p_a(c)=\Pr[Z^2\in I_a(c)]`$. For $`c>0`$,

```math
 p'_a(c)=\frac{g(c/(1-a))}{1-a}-\frac{g(c/(1+a))}{1+a}.
```

The ratio of the first term to the second is $\sqrt{(1+a)/(1-a)}\exp(-ac/(1-a^2))$. It decreases through one at $c_a$. The unique maximum is $`p_a(c_a)=B(a)`$. The interval convergence in Section 2 is uniform over **all** choices $c=c_n$. Hence for errors $a_n\to a$, even randomized answers independent of $f$ have success at most $B(a_n)+o(1)=B(a)+o(1)$. The fixed choice $c=1$ at $a=1/4$ uses $[4/5,4/3]$.

For $`b<B(a)`$ fix any positive rational $c$ sufficiently close to $c_a$. Returning $c/N$ works at error $a$ for all sufficiently large $n$. A finite initial segment can be handled by exhaustive evaluation without changing polynomial time. This is an existence claim for each fixed pair. Section 1 needs no cutoff.

For equality, take positive polynomial-time rationals $`c_n\to c_a`$. Such a sequence exists even if the original convergent rational sequence is merely computable. Run its sequential generator for $n$ steps and keep the last complete positive output, defaulting to 1. For each fixed $`\delta>0`$ with $`a+\delta<1`$, strict interval inclusion gives $`p_{a+\delta}(c_a)>B(a)`$. Thus eventually $c_n/N$ succeeds on at least $B(a)$ at that error. Taking a decreasing sequence of such $\delta$ and increasing corresponding cutoffs proves that **one** vanishing slack sequence works, with exact evaluation on a finite prefix. The slack is only a witness in the definition. No advice depending on $n$ is used. Conversely, for size-only deterministic rational answers attaining this boundary, uniform interval convergence, uniqueness of the maximum and vanishing tails force $`c_n\to c_a`$. The computability qualification avoids silently encoding arbitrary real numbers in a finite program.

## 4. What the original sampling budget can certify

[Theorem 6 and Corollary 10 of BMS](https://arxiv.org/abs/1504.07999v2) extract quarter-relative accuracy on a $1/24$ fraction from a hypothetical classical sampler with $\ell_1$ error $1/192$. There is a stronger transfer for the same budget. This matters because a hardness assumption used in that argument would need to survive the easy region above.

Write $f=g+\gamma\cdot x$ with $g$ having no linear term. For each $g$ the IQP output distribution is $p_g(y)=Q(g+y\cdot x)$, by expanding the two Hadamard transforms. If $q_g$ approximates it with mean $\ell_1$ error at most $\Delta$ over $g$, then with $W=Nq_g(\gamma)$,

```math
 \mathbb E_{g,\gamma}|W-X|\le\Delta.
```

For $`0<\Delta<a`$, define $`t>0`$ by

```math
 a M(t)=\Delta,\qquad H(t)=\Pr(|Z|\le t),\qquad
 M(t)=\mathbb E[Z^2\mathbf1_{|Z|\le t}]
     =H(t)-\sqrt{2/\pi}\,t e^{-t^2/2}.
```

Integration by parts gives the identity and $M$ increases strictly from 0 to 1. For the failure set $`F=\{|W-X|>aX\}`$ one has

```math
 \Delta/a\ \ge\ \mathbb E[X\mathbf1_F]\ \ge\
 \mathbb E[X\mathbf1_{X\le t^2}]+t^2(\Pr(F)-\Pr(X\le t^2)).
```

The second inequality follows pointwise by multiplying the difference of the two indicators by $X-t^2$. The truncated expectation tends to $M(t)$ by Section 2, since its only positive discontinuity has zero limiting mass. The limiting inferior of the success fraction is at least $1-H(t)$. At $(a,\Delta)=(1/4,1/192)$ this is in $(0.66280824,0.66280826)$, so **every sufficiently large size admits at least a $0.6628$ fraction**. Approximating $W$ with relative error $\eta_n=o(1)$ on a successful input changes the error bound to $a+(1+a)\eta_n$. Thus the usual [Stockmeyer approximate counting step](https://doi.org/10.1137/0214060) for an efficient sampler gives the same fraction of good inputs with high internal confidence per such input. The deterministic fraction bound itself concerns the sampler probabilities and uses no counting theorem.

For completeness, here is a counting argument for a classical sampler using $r=\mathrm{poly}(n)$ fair bits, padding unused randomness. Let $M$ of the $2^r$ tapes yield the specified output. Detect $M=0$ by one NP query. Otherwise, for each $i=0,\ldots,r$, hash tapes to $i$ bits by a uniform binary affine map. Let $Y_i$ count successful tapes hashed to zero. Pairwise independence gives mean $\lambda_i=M2^{-i}$ and variance at most $\lambda_i$. Compute $\min(Y_i,B)$ for $B=4n+16$ using NP questions asking for lists of up to $B$ distinct such tapes. For every $\lambda_i\le4$, truncation decreases the mean by at most $4/(B-4)$, since on $`Y_i>B`$ the excess is at most $`(Y_i-\lambda_i)^2/(B-\lambda_i)`$. For $\lambda_i\ge4$, restricting to any $4\cdot 2^i$ successful tapes gives a lower bound $4-4/(B-4)$ on the truncated mean.

Estimate all truncated means to additive $1/n$ with simultaneous confidence at least $1-1/n$ using independent repetitions. For example $\lceil (r+1) B^2 n^3\rceil$ samples per level suffice by the variance bound $B^2$ and a union bound. On this event the first level with measured mean at most 2 exists since $\lambda_r\le1$, has $`\lambda_i<4`$, and has $\lambda_i\ge 1-1/(2n)$ by the previous level or $M\ge1$ if $i=0$. Thus its measured mean times $2^{i-r}$ approximates $q_g(\gamma)$ to relative error $O(1/n)$. This proves the stated computational transfer.

This transfer is sharp for judging the unmodified probabilities $q_g$ from the metric alone, even with a separate budget for every $g$. To see this, use the consequence of Section 5 below that for typical $g$ the empirical distribution of $Np_g(y)$ over $y$ converges in probability to $Z^2$. Fix $`s<t`$ and $`a<d<1`$ so that $`d M(s)<\Delta`$. The outcomes with $`0<Np_g(y)\le s^2`$ have fraction tending to $H(s)$ and total probability tending to $M(s)$ in probability. Whenever $d$ times this mass fits the budget, change these probabilities by $\pm d p_g(y)$, splitting their total mass in half in any order. Split at most one outcome fractionally at the boundary so the changes sum to zero. Otherwise leave $p_g$ unchanged. All probabilities stay nonnegative. All selected outcomes except possibly one fail even at error $a+o(1)$. Taking $s\uparrow t$ proves sharpness in this sense. This construction is a statement about distributions with no efficiency requirement.

## 5. How much can fixed linear observations improve the estimate?

Here and in Sections 6–7 the bounds are on specified classes of estimators. We allow unlimited postprocessing in the observation models. These results quantify how much information about the coefficients is needed to exceed the easy region and do not give a running-time lower bound for reading the entire input.

### 5.1. An approximation lemma for a random coset

A fixed collection of parity queries on the $D(n)$ coefficients is a binary linear map. Let $K$ be its kernel, viewed as a space of polynomials, with $d=\dim K$. Given the answers, the conditional law is uniform on $f+K$. Partition the argument space $\mathbb F_2^n$ into fibers of $x\mapsto(h(x))_{h\in K}$, equivalently by evaluations on a basis of $K$. For any union $S$ of fibers put

```math
 p=|S|/N,\qquad A(f)=G_{\mathbf1_S}(f),\quad
 R(f)=G_{\mathbf1_{S^c}}(f).
```

Suppose along a sequence of sizes $`p\to p_0<1`$ and the largest fiber outside $S$ has mass $o(1)$, with mass measured under uniform $x$. Let $h$ be uniform on $K$ and $Z'$ an independent standard normal. Then

```math
 \mathbb E_f\sup_{I}\left|
 \Pr_h[X(f+h)\in I]-
 \Pr_{h,Z'}[(A(f+h)+\sqrt{1-p}\,Z')^2\in I]\right|\longrightarrow0, \tag{4}
```

where $I$ ranges over closed intervals in $`[0,\infty)`$. The statement concerns a typical observed coset.

**Proof.** Write $U_j(f)$ and $V_j(f)$ for the two conditional $j$-th moments in (4). For fixed $j$, $`\mathbb E_f(U_j-V_j)^2=o(1)`$. To prove this, expand the square with independent $h,h'$ in the two factors and independent replacement normals as needed. By (3), every resulting moment of the shifted $A,R$ can be replaced up to $O_j(2^{-n})$ by its Gaussian pairing sum. Shifts simply multiply the weights by $(-1)^{h(x)}$. Only even total degrees occur after the independent normal integrations.

In that Gaussian calculation all $A$ variables are independent of all $R$ variables by disjoint support. Both residuals have variance $1-p$ and their covariance is

```math
 \rho(h+h')=N^{-1}\sum_{x\notin S}(-1)^{h(x)+h'(x)}.
```

If this covariance is set to zero the four terms cancel, since the two residuals then have precisely the replacement law. Every remaining pairing term has a factor $\rho$ and all covariances have absolute value at most one. By character orthogonality

```math
 \mathbb E_{h,h'}\rho(h+h')^2
 =\sum_{T\ \mathrm{fiber},\,T\subseteq S^c}(|T|/N)^2=o(1).
```

Cauchy–Schwarz gives the claim.

For a detailed passage to intervals, symmetrize the square roots of both conditional laws. Their conditional characteristic functions differ by $o(1)$ in mean absolute value at each fixed argument. Indeed the Taylor polynomials use $`U_j-V_j`$, and the unconditional moments of both squared variables tend to $(2j-1)!!$ by (3), so the remainder estimate of Section 2 applies after averaging. Smooth both signed laws by the same normal kernel of standard deviation $\eta$. Fourier integration as in Section 2 now bounds the expected supremum of the density difference by the integral of the expected absolute characteristic-function difference times $e^{-\eta^2t^2/2}/(2\pi)$, which goes to zero. On bounded intervals this controls probabilities uniformly. Tails in expectation are bounded by the unconditional second moments divided by the squared cutoff. The unsmoothed second signed law is a mixture of normals of variance $1-p$ and has uniformly bounded density for large $n$. Bracket the first unsmoothed distribution function between its smoothed values at arguments shifted by $\pm\sqrt\eta$, with error $\eta$, then do the same for the second. Its bounded density costs only $O(\sqrt\eta)$ for the shifts. Letting $\eta\downarrow0$ proves expected uniform agreement of distribution functions. Squaring takes an interval back to at most two intervals, proving (4).

In particular if $K$ contains all linear polynomials, all fibers are singletons and $S=\varnothing$ works. This proves the empirical assertion in Section 4 for uniform shifts of the linear part. The same conclusion holds for **any** fixed sequence of kernels whose largest fiber has vanishing mass, including one hiding just a growing number of independent linear coordinates.

### 5.2. Exact limits in ranges of missing dimensions

For $`0\le p<1`$ define

```math
 V_a(p)=\mathbb E_{U}\left[
 \sup_{c\ge0}\Pr_{Z'}\!\left((\sqrt p\,U+\sqrt{1-p}\,Z')^2\in I_a(c)\right)
 \right],
```

where $U,Z'$ are independent standard normals. This is the optimal success when one observes a Gaussian component of variance $p$ and must predict the square of the sum. It is continuous for $`p<1`$ and $`0<a<1`$. On compact parameter sets with bounded $U$, the tails as $c\to\infty$ vanish uniformly and the finite- $c$ probabilities are jointly continuous. Then use bounded convergence. The same continuity applies to the optimized probability as a function of the observed shift. Suprema may be taken over countable dense sets by continuity. One has $V_a(0)=B(a)$, and $V_a$ is nondecreasing. Split the observed component into independent normal components of variances $p_1$ and $`p_2-p_1`$ for $`p_1<p_2`$. Observing both is as useful as their sum by independence of the residual and permits ignoring the second. Also $`V_a(p)>B(a)`$ for $`p>0`$. Using $c_a$ unconditionally achieves $B(a)$, while for sufficiently large absolute observed shift $z$, using $c=z^2$ succeeds with conditional probability tending to one and $c_a$ with probability tending to zero.

**Query theorem.** Allow at most $D(n)-d$ queries, each a fixed binary linear form of the coefficient vector. Alternatively allow adaptive queries of individual coefficient bits. Use the corresponding column below. Let $k,l$ be fixed nonnegative integers with $k+l\ge1$, and put

```math
 D_k=D(n)-D(n-k),\qquad
 d_{k,l}=D_k+l(n-k-1)-\binom l2,\qquad
 p_{k,l}=2^{-k}\left(\tfrac12+2^{-l-1}\right),\qquad
 L_n=\log\log n .
```

For any of the stated lower bounds on $d$ the limiting superior success at error $a+o(1)$ is at most $`V_a(p_{k,l})`$. All uses of $\omega$ in the table denote positive excess divided by the indicated quantity tending to infinity.

| Range | Fixed linear forms | Adaptive individual bits |
|---|---|---|
| $l=0,\ k\ge1$ | $d-D_{k-1}=\omega(n)$ | $`d-D_{k-1}=\omega(n L_n^2)`$ |
| $l\ge1,\ k\ge0$ | $d-D_k-(l-1)n=\omega(1)$ | $`d-D_k-(l-1)n=\omega(L_n^3)`$ |

If also $d\le d_{k,l}$ the bound is attained in the limit in both models with unrestricted computation. In particular if $d/\binom n2\to\lambda\in(k-1,k)$, the exact optimum tends to $V_a(2^{-k})$. If $d=\omega(n^2)$, let $k$ grow after taking the limiting superior for each fixed $k$. Then the optimum tends to $B(a)$. Independent coins cannot raise any upper bound since one can fix them to maximize the fraction at each size.

**Construction.** Leave unread the monomials touching at least one of the first $k$ variables, and among the rest all those containing some pair $`\{k+1,k+1+i\}`$ for $1\le i\le l$. The first group costs $D_k$ missing dimensions. Each pair in the second group belongs to $n-k-1$ monomials and any two pairs overlap in one triple, with no higher overlaps. The total is $d_{k,l}$. Let $S$ be the arguments on which all unread monomials vanish. They have the first $k$ bits zero, and either bit $k+1$ zero or that bit one and the next $l$ bits zero. Hence $S$ has mass $p_{k,l}$. Every other fiber is a singleton since an active singleton or pair and its products with single variables identify the argument. The value $A(f)$ on $S$ is known from the queries and invariant under $K$. By (3), $A(f)^2$ converges in law to $p_{k,l} Z^2$. Thus (4) gives the lower bound by optimizing for that known shift. One may first use finite rational grids of answers and then exhaust the positive rationals. Computing $A$ can take exponential time.

### 5.3. A combinatorial lemma for both query bounds

Let $\mathcal E$ be a family of distinct nonempty subsets of $[n]$ of size at most three. A group consists of $r$ members $C\cup P_i$ with a common center $C$ and nonempty disjoint remainders $P_i$, each disjoint from $C$. We will use at most $b_0=k+l+1$ groups, with all remainders disjoint across groups and avoiding every center. Let $S_0$ consist of bit strings on which none of the centers is all ones, counting the empty center as always all ones.

For $r\ge1$ we can obtain $`|S_0|/N\le p_{k,l}`$ whenever $|\mathcal E|$ exceeds the corresponding threshold in (5).

```math
 \begin{array}{ll}
 D_{k-1}+O_{k,l}(nr^2) & (l=0),\\
 D_k+(l-1)n+O_{k,l}(r^3)&(l\ge1,\ r=o(\sqrt n)).
 \end{array} \tag{5}
```

In the second line it suffices to impose $r=o(\sqrt n)$ in applications as $n$ grows. The constants implicit in (5) can be taken sufficiently large depending only on $k,l$.

Here are details. If there are $r$ disjoint members, use them as one group with empty center. Otherwise the union $W$ of a maximal disjoint family meets all members and has fewer than $3r$ vertices. Call a vertex rich if it has at least $T=10(b_0+1)r$ disjoint nonempty remainders in members containing it. A vertex that is not rich has all its nonempty remainders met by fewer than $2T$ vertices, by taking a maximal disjoint family. Thus it belongs to at most $1+2Tn$ members, since at most $n$ members can contain a given pair.

If fewer than $k$ vertices are rich, the members meeting any of these vertices number at most $D_{k-1}$, and the others number $O_{k,l}(nr^2)$ by using $W$. This contradicts the first size hypothesis. It also contradicts the second when $k\ge1$ and $r=o(\sqrt n)$ because $`D_k-D_{k-1}\sim n^2/2`$. When $k=0$ this case is empty. For $l=0$ use $k$ rich singleton centers. For $l\ge1$, if at least $k+1$ vertices are rich use $k+1$ singleton centers. Either choice gives the required mass bound.

The remaining case has exactly $k$ rich vertices and $l\ge1$. Remove all members meeting those vertices, losing at most $D_k$. Apart from fewer than $3r$ singleton members, each remaining member contains one of $O_{k,l}(r^2)$ pairs. Indeed use each non-rich vertex in $W$ and a cover of its remainders, restricting to the remaining members. Among these pairs there must be at least $l$ distinct pairs having $T$ nonempty remainders each. Otherwise the family remaining has size at most $(l-1)n+O_{k,l}(r^3)$, since each other pair covers at most $1+T$ members. For a fixed pair all nonempty remainders are distinct singletons.

Use the $k$ rich vertices and these $l$ pairs as centers. The probability that none of the pairs is all ones is at most $1/2+2^{-l-1}$. In any ordering the $j$-th pair contributes at least $2^{-j-1}$ new probability to the union, by setting it to ones and fixing one vertex outside it from each earlier pair to zero. The pairs avoid the $k$ rich vertices. Multiplication by $2^{-k}$ proves the bound on $S_0$. In every case with multiple centers choose the $r$ remainders per center greedily from the $T$ candidates. At most $`2b_0+3b_0r`$ candidates per center are excluded by center vertices and previously used remainders, so this is possible.

### 5.4. Upper bound for fixed linear forms

Take $S$ to be the union of fibers of mass at least $1/m_n$ where $m_n\to\infty$ sufficiently slowly, say the square root of the positive excess on the left side of the relevant fixed-query condition in the table. At most $m_n$ fibers are used. Within $K$, at most one linear equation per such fiber forces vanishing throughout it. Hence the space of degree-at-most-three polynomials vanishing on $S$ has dimension at least $d-m_n$. We show $\limsup |S|/N\le p_{k,l}$.

We may assume $S$ nonempty. Order squarefree monomials by degree then lexicographically on exponent vectors. Greedily keep a monomial if its evaluations on $S$ are independent of earlier ones, going through **all** degrees. The family $\mathcal D$ of kept supports has size $|S|$, since point indicators are polynomials, and is downward closed. Indeed, if a monomial was rejected, multiply its linear dependence by any disjoint extra monomial and reduce squares. Earlier monomials remain earlier, either by loss of degree or by unchanged lexicographic order on multiplying disjoint supports. Thus all supersets are rejected. By rank-nullity at least $d-m_n$ supports of sizes at most three are rejected, none empty.

For each fixed $r$ the family of these rejected supports satisfies (5) for all large $n$. A uniform subset belonging to $\mathcal D$ avoids all the rejected supports. When any one center is all ones it must avoid all $r$ corresponding remainders, which has probability at most $(7/8)^r$ by disjointness. Thus $`|S|/N=|\mathcal D|/N\le p_{k,l}+b_0(7/8)^r`$. Letting $r$ grow proves the claim.

Take a subsequence with $p=|S|/N\to p_0$ and apply (4). In the replacement law we may optimize separately for each $A(f+h)$, which can only help. Averaging over $f,h$ makes $f+h$ uniform. By (3) and Section 2, $A(f+h)^2$ converges in law to $p_0 Z^2$ (use its mean when $p_0=0$). The optimized conditional probability is even in the shift. Continuity and tightness therefore give the upper bound $`V_a(p_0)\le V_a(p_{k,l})`$.

## 6. Proof for adaptive individual coefficient queries

The issue with adaptive queries is that the unobserved positions can themselves depend on the polynomial. We prove simultaneous concentration for small collections as in Section 5.3, then recover the law of the invariant shift by removing a common Gaussian factor.

Choose an integer $r$ with $r/L_n\to\infty$ and $r\le\log n$ so slowly growing relative to the excess in the adaptive column that (5) applies at every leaf. This is possible by the powers of $L_n$ in the table. For each allowed collection $\mathcal M$ of groups, let $K_{\mathcal M}$ be the span of the selected monomials, $p=|S_0|/N$, and

```math
 R_{\mathcal M}(f)=G_{\mathbf1_{S_0^c}}(f),\qquad
 \mu_j(p)=\mathbb E[(\sqrt{1-p}\,Z)^j].
```

We restrict to $`p\le p_*=p_{k,l}`$. For every fixed positive integer $j$, even or odd,

```math
 \max_{\mathcal M}
 \left|\mathbb E_{h\in K_{\mathcal M}} R_{\mathcal M}(f+h)^j-\mu_j(p)\right|
 \ \longrightarrow\ 0\quad\text{in probability over }f. \tag{6}
```

To see this, take $s=\lceil 100(b_0+1)\log n\rceil$ with natural logarithms and raise the centered average for one collection to power $2s$. Use independent shifts $`h_1,\ldots,h_{2s}`$ in its expansion. By (3) the expectation differs from its centered Gaussian calculation by at most

```math
 (1+|\mu_j(p)|)^{2s}2^{2(2js)^2-n}.
```

For odd $j$ the centering term is zero, so that (3) still applies to an even total degree. The Gaussian variables have variance $1-p$ and covariance $`\rho(h_i+h_e)`$ between groups of factors $i,e$, with $\rho$ as in Section 5.1 for $S=S_0$. We use only the formula for $\rho$ as a sum on $S_0^c$, which is valid for any subset even if $S_0$ is a proper subset of a fiber.

For a uniform shift $h$ one has $\mathbb E_h|\rho(h)|\le(7/8)^r$. Condition the sum over arguments on the bits in the union of centers. Outside $S_0$ at least one group is active. Its $r$ disjoint remainders each have size $q$ between 1 and 3 and contribute sign mean 1 if their coefficient is zero and $1-2^{1-q}$ otherwise. All active factors multiply by disjointness and are in $[0,1]$. The coefficients are independent since the selected monomials are distinct. Each of the $r$ factors has mean $1-2^{-q}\le7/8$ over shifts, giving the claim.

In the Gaussian pairing sum centering removes exactly those pairings with some group of $j$ factors paired wholly internally. This is inclusion and exclusion since an internal group contributes $\mu_j(p)$. Join the $2s$ groups of factors connected by cross pairs. With no isolated vertices a spanning forest has at least $s$ edges. The shift differences along a forest are independent uniform vectors in $K_{\mathcal M}$, by adjoining one root value per component to make an invertible change of variables. Keep the covariance factor of one cross pair per forest edge and bound the other factors by one in absolute value. The expected contribution per pairing is bounded by $(7/8)^{rs}$. There are at most $(2js)^{js}$ pairings.

For large $n$ there are at most $n^{6 b_0 r}$ collections by listing the centers and remainders. For a fixed tolerance $`\xi>0`$, the union bound and Markov's inequality give a failure probability at most

```math
 n^{6b_0r}\xi^{-2s}\left[(2js)^{js}(7/8)^{rs}
             +(1+\mathbb E|Z|^j)^{2s}2^{2(2js)^2-n}\right]=o(1).
```

For the first term, $`100(b_0+1)\log(8/7)>6b_0`$ and $s\log s=o(rs)$. In the second all positive log terms are $`O_{j,b_0,\xi}((\log n)^2)`$. This proves (6).

Consequently the conditional distributions of the signed residuals converge uniformly on intervals to their respective centered normals, simultaneously in probability over the collections. Otherwise along a subsequence there would be positive probability of a fixed discrepancy for some collection. Intersect that event with accuracy $1/i$ for the first $i$ moments of every collection, choosing a sufficiently late subsequence member for each $i$ by (6). Standardizing by $`\sqrt{1-p}\ge\sqrt{1-p_*}>0`$ produces deterministic counterexamples to the normal moment implication. For signed variables the proof of that implication uses the Taylor expansion of $e^{itx}$ in Section 2 with the same even-order remainder and the known odd moments.

Choose a collection among the unread positions by a fixed rule at each leaf. Flipping any subset of the chosen positions preserves the entire transcript and the output. Uniform averaging over these subcubes preserves the uniform input law since each leaf is a union of its subcubes. Put $`A=G_{\mathbf1_{S_0}}(f)`$ for the chosen collection. It is invariant under the flips, even if the transcript alone does not determine it. The conditional law of $X(f+h)$ may therefore be replaced by $`(A+\sqrt{1-p}\,Z)^2`$ with expected uniform interval error $o(1)$, since each test pulls back to at most two residual intervals and the discrepancies are bounded. In particular this holds for the answer at that leaf. Unconditionally the replacement also converges in law to $Z^2$.

To handle the varying $p$, split the replacement normal and give the estimator the additional observation

```math
 Y=A+\sqrt{p_*-p}\,Z_1,\qquad
 (Y+\sqrt{1-p_*}\,Z_2)^2
```

where the second expression is the replacement target and $`Z_1,Z_2`$ are independent standard normals independent of $f$. Its convergence to $Z^2$ gives, for all real $t$,

```math
 \mathbb E\cos(tY)\ e^{-(1-p_*)t^2/2}\longrightarrow e^{-t^2/2},
```

by testing with $\cos(t\sqrt{x})$. Hence $Y^2$ converges in law to $`p_* Z^2`$. Indeed the symmetrized $Y$ has the indicated converging characteristic functions and is tight since the sum with the independent normal is tight. The smoothing argument of Section 2 applies with tightness replacing the moment tail bound. Optimizing the answer for $Y$ as in Section 5.2 now bounds the limiting superior by $`V_a(p_*)`$. This completes the adaptive proof.

## 7. A restriction on tests of the answer, even using all coefficients

Here is a different obstruction with no limit on the number of bits read. Fix $`0<\theta<1/2`$. Suppose that for each fixed positive rational $q$, the bit $`\mathbf1_{\{N\mathcal O(f)\le q\}}`$ is approximable with disagreement probability $o(1)$ under uniform $f$ by a polynomial in the coefficient bits over $\mathbb F_2$ of degree at most $\theta\log_2 n$. Then success is at most $B(a)+o(1)$. The approximating polynomials can depend on $n,q$ and can be dense.

To prove this, fix $j\ge1$, write $F(f)=X(f)^j-(2j-1)!!$, and take any such polynomial $P$. Let $l=\lfloor\theta\log_2 n\rfloor+1$, $m=2^l$. Uniform independent polynomial inputs $`f,h_1,\ldots,h_l`$ give

```math
 |\mathbb E_f F(f)(-1)^{P(f)}|^m
 \le \mathbb E_{f,h_1,\ldots,h_l}
       \prod_{v\in\mathbb F_2^l} F\!\left(f+\sum_i v_i h_i\right).
 \tag{7}
```

Indeed for any real function $L$ on the coefficient space, $`(\mathbb E_f L(f))^2=\mathbb E_{f,h} L(f)L(f+h)`$. Iterate this identity on the product over existing shifts, using the square of the mean bounded by the mean square over those shifts. The signs drop out because $l$ differences annihilate $P$.

Apply (3) conditional on the shifts as in Section 6. The total replacement error is at most $(1+(2j-1)!!)^m 2^{2(2jm)^2-n}$. In each remaining pairing there is a cross pair between two different cube vertices. Its covariance is the normalized sign sum of a uniform polynomial, since their difference is a nonempty sum of independent shifts. Its expected absolute value is at most $N^{-1/2}$ by (1). All other factors have absolute value at most one. The absolute Gaussian contribution is at most $(2jm)^{jm} N^{-1/2}$. Since $m=O(n^\theta)$, the right side of (7) is at most $2^{-\Omega(n)}$ for fixed $j$. Even after taking the $m$-th root it tends to zero.

Consequently for any threshold event $E$ in the statement, $`\mathbb E[F\mathbf1_E]=o(1)`$ by (3), the sign representation of a bit and Cauchy–Schwarz on the disagreement set. The same holds for any fixed bin between thresholds by subtraction. Along a subsequence where the bin probabilities converge, conditioning on any bin of positive limiting probability gives all the limiting moments of $Z^2$, hence uniform interval convergence. Bins of zero limiting probability contribute $o(1)$.

For completeness, use a finite positive rational grid between a small $u$ and a large $v$. For $c$ in a bin $(x,y]$, success implies $`X\in[x/(1+a_n),y/(1-a_n)]`$ with $a_n\to a$. By uniform continuity of the limiting distribution function its mass is at most $B(a)+o(1)$ plus a term tending to zero with the mesh. Answers $c\le u$ can succeed only at $X\le u/(1-a_n)$ and answers $`c>v`$ only at $`X>v/(1+a_n)`$. These tail contributions vanish as $u\downarrow0$, $v\uparrow\infty$. Apply the finite-bin argument to a subsequence attaining the limiting superior, taking a further subsequence for the finitely many probabilities, then refine the grid. This proves the assertion.

## 8. A barrier to deterministic reductions for every $`b<1`$

Above the easy region one can still rule out ordinary deterministic Turing reductions under the usual separation assumption. This argument applies to reductions required to work with **any** estimator meeting the fraction promise, including computationally unbounded oracles. It even allows the reduction to depend on the oracle. We give it separately because it does not rule out the full randomized reduction in the question.

Fix $`b<1`$. Unless $\#\mathrm P\subseteq\mathrm{FP}$ there is one oracle that is **exact on at least a $b$ fraction at each size** and against which **no** deterministic polynomial-time oracle machine solves a fixed hard counting function on all sufficiently long inputs. Unless $\#\mathrm P\subseteq\mathrm{FBPP}^{\mathrm{NP}}$, the analogous assertion holds for randomized polynomial-time machines with a separate ordinary NP oracle using at most $O((\log m)^3)$ random bits on length- $m$ inputs. Here the randomized success threshold is $2/3$. The bound on random bits is only for the latter obstruction.

**Proof.** Choose a counting function outside the respective class. Enumerate clocked machines of the given type, repeating each infinitely often, with explicit polynomial time and randomness caps. For the randomized case one may fix the ordinary NP oracle to circuit satisfiability. Build a single estimator by successively fixing its tables through finite, increasing size cutoffs. On malformed queries use zero. At a stage consider a machine with time cap $T(m)$ and coin cap $R(m)$, zero in the deterministic case. Take a constant integer $C$ large enough that for $u=\lceil C\log_2(m+2)\rceil$ and all sufficiently large $m$,

```math
 2^{R(m)} T(m) \ \le\ (1-b)\,2^{D(u+1)}.
```

Such a $C$ exists because $D(n)\sim n^3/6$.

Simulate the machine on length $m$ with the previously fixed finite tables hardwired. On new queries of size $n\le u$ compute $Q$ exactly by direct summation in polynomial time in $m$. Answer zero on larger new queries. This simulation belongs to the respective base model. In the randomized model the simulator just uses its own random tape, without enumerating tapes. There are arbitrarily long inputs on which it fails the required correctness threshold, since otherwise a finite patch would solve the counting function. Choose one such input so long that $u$ exceeds the previous cutoff and the displayed inequality holds.

Fix all new sizes through the maximum of $u$ and the largest query size on any tape of this simulation on that input. At these sizes use the exact answer everywhere except the queries above $u$ actually asked on some tape, where we keep zero. Across all tapes there are at most $2^{R(m)}T(m)$ such queries, so the per-size fractions are respected. The construction of the tables is not time constrained. Every transcript on this input is now preserved, by induction on queries. Repeating the stages with input lengths increasing forces infinitely many failures for every listed machine. This proves the claim.

The oracle can even be made exact on a $1-o(1)$ fraction by choosing $C$ so the displayed cardinality ratio tends to zero and taking the chosen lengths sufficiently large at each stage. The argument does not use the freedom to increase the allowed relative error on any finite prefix. A reduction using sufficiently many random bits to produce uniform large queries can exceed the transcript bound. No separation for unrestricted randomized reductions follows from this argument.

## 9. Source comparison and the endpoint $b=1$

[Bremner, Montanaro and Shepherd, Conjecture 3](https://doi.org/10.1103/PhysRevLett.117.080501) and their [2017 Conjecture 2](https://doi.org/10.22331/q-2017-04-25-8) use the numerical pair addressed in Section 1. Under the specified fraction-of-inputs interpretation, an estimator may succeed by covering a region of appreciable probability mass. The zero estimator discussed in the proposal misses this possibility at $`a<1`$. The finite algorithm uses the same low moments as the sampling argument, with a translation symmetry to implement a distribution over positive answers deterministically. [Dalzell et al.](https://doi.org/10.22331/q-2020-05-11-264) already supplied the higher moments behind Section 3. Their Theorem 6 concerns exact signed gaps with only the linear part randomized. Their Theorem 8, which is directly relevant here, concerns the full ensemble. The moment limit itself is prior work. Our unrestricted result gives no sampling algorithm and no conclusion that classical approximate IQP sampling is easy.

The proposal's claim of openness for every pair also needs an endpoint qualification. At $b=1$ every polynomial must be handled, because the distribution has finite full support at each size. The [BMS Appendix D worst-case result](https://arxiv.org/abs/1504.07999v2) applies with amplification. Here is a direct explanation for squared gaps for any fixed relative bound $`a'<1`$.

Let $K$ count accepting witnesses of an arbitrary polynomial-time predicate on $m$ bits, represented by a polynomial-size Boolean circuit. For any integer $t\in[0,2^m]$, use a selector bit to output either the predicate or the complement of $`[x<t]`$. Its signed sum is $2(t-K)$. Introduce one variable per gate value and one multiplier bit per gate. With AND, XOR and NOT gates, write each gate equation as $`z_i=P_i`$ with $\deg P_i\le2$. Add $`\sum_i y_i(z_i+P_i)`$ to the output bit, with $y_i$ the multiplier for gate $i$. Summing over the multipliers annihilates incorrect assignments and multiplies the signed sum by $2^{\#\mathrm{gates}}$ on the unique correct gate assignment for each input. Multilinearize and drop any constant. The resulting degree-at-most-three squared normalized gap is a known positive dyadic factor times $(K-t)^2$.

In a current integer interval of width $w$ containing $K$, test a grid of integers with spacing of $\lfloor w/L\rfloor$ (shortening the last step if necessary) including both endpoints for a fixed integer $`L>4\sqrt{(1+a')/(1-a')}`$. If $`w<L`$ test every integer. After rescaling by the known factors, the minimizing response has distance to $K$ at most $`\sqrt{(1+a')/(1-a')}\,w/L<w/4`$ for $w\ge L$, by comparison to a nearest grid point. Intersect with the interval of radius $w/4$ about that minimizer and round inward to integers. When all integers are tested the zero answer identifies $K$. For $w\ge L$, $\lfloor w/L\rfloor\ge w/(2L)$, so each of the $O(m+1)$ rounds uses only $O(L)$ queries. For an eventual error $a+o(1)$ choose $`a<a'<1`$ and pad by unused bits past the fixed finite exceptions for the estimator in question. This is the ordinary worst-case implication, using the usual convention of efficiently readable rational estimates. These queries are structured and do not establish a reduction with uniform query marginals.

There is a quantifier subtlety if one insists on a single reduction correct on **every** input for **every** oracle with its own unspecified vanishing slack. For any finite cutoff an oracle may return zero through that cutoff and exact answers later, taking slack $1-a$ on the finite prefix and zero later. For each input take the cutoff beyond the polynomial bound on query sizes. Such a universal reduction would already work against the identically zero oracle, for every pair. This finite-prefix observation disappears with a prescribed small error bound at all queried sizes or the usual per-estimator asymptotic convention. The negative result in Section 1 works even with zero slack at every size and is independent of this subtlety.

## Verification scope

Run `python3 -B verify_all.py` with Python 3.8 or later. It uses the standard library and checks (1)–(2), the estimator and its exact branch, small mixed moments, covariance and fiber identities, the pair-center inequality on six vertices, examples of (7) and the refinement step, and rational enclosures for the numerical claims in Sections 3–4. The function `estimate(n, monomials)` implements Section 1 with a set of integer masks, one per nonzero monomial. Bit $i-1$ represents variable $x_i$, so `estimate(3, {7})` returns $9/16$. Only the verification routines enumerate the inputs and cross-check the basis by enumerating kernel vectors. The three deliberate negative controls must fail their certificate checks. For the analytic enclosures, the verifier bounds $\pi$ by the alternating arctangent series in Machin's identity and bounds $\log((1+a)/(1-a))$ by the positive odd-power series with geometric tail. It brackets square roots by integer arithmetic. Termwise integration of the alternating series for $e^{-u^2/2}$ gives enclosing bounds on both $H$ and $M$ throughout the required range $0\le u\le\sqrt2$. For the sampler budget it brackets the root by $`0.436039255<t<0.436039256`$. The finite computations supplement the proofs of the asymptotic statements.

