# PC-247 • Uncomputability even for self-adjoint mixtures of orthogonal channels

## Result and provenance

**The answer is no.** There is no uniform algorithm of the specified kind. Dimensions vary. In fact, take **any** computable sequence of positive rationals $w(D)$ tending to infinity. Even error one qubit per use is impossible on the following simultaneous promises.

* The input and output have the same dimension $D$, a power of two.
* The channel $T$ is self-adjoint for the Hilbert–Schmidt inner product. It is a finite mixture, with rational probabilities, of $X\mapsto OXO^{\mathsf T}$ for **real rational orthogonal** matrices $O$. The mixture itself can be supplied.
* Its unnormalized Choi matrix is positive definite and

```math
  \kappa(T):=D\left\|J_T-I_{D^2}/D\right\|_F^2\le w(D).
  \tag{1}
```

  Here $`\|X\|_F^2=\mathrm{Tr}(X^\dagger X)`$. For example take $w(D)=1+\lfloor\log_2 D\rfloor$.

For comparison, every square channel satisfies

```math
0\le Q(T)\le \tfrac12\log_2(1+\kappa(T)).
\tag{2}
```

Thus (1) allows arbitrarily slow divergence of a parameter that gives a dimension-independent capacity bound when bounded. We leave bounded nonzero $\kappa$ at general precision open. Closeness here concerns a matrix norm, with **no** promise of closeness in diamond norm.

[Physics Commons, PC-247](https://openrsi.foundation/openrsi-physics/#commons/p/PC-247) ([collection DOI](https://doi.org/10.5281/zenodo.25305117)) records a literature check on 2026-11-29. [Mingkun Xiao, arXiv:2612.19998v1](https://arxiv.org/abs/2612.19998v1), dated December 12, already gives the negative answer in its Theorem 1, including positive definite Gaussian-rational Choi matrices at accuracy one. [Jinzhao Wang, Hexagon 2612.02176v1](https://hexagonmath.org/pdf/2612.02176v1) subsequently claims a different reduction with real rational entries and even sublogarithmic additive errors. Both are preprints. The general negative answer is prior work. No priority for it is claimed here.

This proof develops Xiao's permutation and weak-signal method. It derives the needed channel gap below, without assuming either recent capacity theorem. Distinct steps here include a single real projection that also hides the letter register, a distance-code argument, a direct count of repeated matches in the actual sampled set, a search avoiding effective soundness constants, and an orthogonal ensemble invariant under transposition proving (1). The last construction and (2) can also be read separately in Sections 6–7. No claim of exhaustive novelty is made. The proof uses the established subgroup-test undecidability theorem stated below and standard finite-dimensional entropy facts. It is a mathematical proof, not a Lean certificate.

## 1. Starting theorem and reduction strategy

Use bits for entropy, write $\log=\log_2$, $\lambda=\ln 2$, and let $h$ be binary entropy. Write $a_n$ for maximum coherent information at length $n$. Purifying the input and applying an isometry gives $I_c=S(B^n)-S(E^n)$, since $RB^nE^n$ is pure. Product inputs give superadditivity, pure inputs give zero, and $a_n\le n\log\dim B$. Hence the formula in the question is $`Q=\sup_n a_n/n`$ (see also [Devetak, Proposition 7](https://arxiv.org/abs/quant-ph/0304127)). Use $`J_N=\sum_{ij}|i\rangle\langle j|\otimes N(|i\rangle\langle j|)`$, so $`\mathrm{Tr}_B J_N=I`$.

**External undecidability theorem used.** A finite test specifies words in $d$ permutations and their inverses, and an allowed set of Boolean answer vectors. At a uniformly random point of a nonempty finite set, answer whether each word fixes that point. The rejection rate is the fraction with a disallowed answer vector. From a program one can effectively make a test such that

* halting gives a finite action with rejection zero,
* nonhalting gives an infimum of rejection rates strictly greater than zero over **all** finite actions.

Here is how this form follows from [Bowen–Chapman–Lubotzky–Vidick, Definition 7.1 and Theorems 7.3–7.4](https://arxiv.org/abs/2408.00110) and [Bowen–Chapman–Vidick, Theorem 2.31](https://arxiv.org/abs/2501.00173). Apply the tailored game reduction and then the subgroup test. A finitely described strategy chooses permutations, and a queried membership in the stabilizer of a random point is the fixed-point bit. Take the union of the finitely many queries and require all positive-probability checks simultaneously. Perfection survives this operation and rejection can only increase. Halting provides the aligned commuting permutation strategy required by completeness. In the other case, rejection tending to zero would give game strategies tending to value one by the soundness bound at the fixed game's finite answer length, contradicting value at most $1/2$. Trivial empty-answer games can be evaluated directly. No numerical constant from that theorem is needed. Pad with a dummy generator and a dummy query if necessary. We compose words with the rightmost letter acting first.

For a finite alphabet and real algebraic states $`\xi_x,\zeta_x`$, put

```math
f_n(p)=S\left(\sum_{\mathbf x}p_{\mathbf x}\bigotimes_i\xi_{x_i}\right)
       -S\left(\sum_{\mathbf x}p_{\mathbf x}\bigotimes_i\zeta_{x_i}\right).
```

Input laws $p$ are unrestricted. Section 2 converts this objective to coherent information. Sections 3–5 construct, for each pair of integers $k\ge1,j\ge 2$, an effectively specified channel and a computable center. Perfection puts capacity on the high side for **every** pair. If rejection is bounded away from zero there is a pair on the low side. Enumerating the pairs alongside ordinary program simulation will decide halting given an estimator. This order of quantifiers permits asymptotic estimates with no unknown constant in the algorithm.

We use [strong subadditivity](https://doi.org/10.1063/1.1666274), entropy concavity, the entropy chain rule and data processing throughout. For classical distributions we use [Pinsker's inequality, Theorem 10.8.1](https://arxiv.org/abs/1106.1445) in the form $`\|p-q\|_1^2\le 2\lambda D(p\|q)`$, with relative entropy in bits. For later estimates let

```math
W_b(v)=2v\log b+(1+v)h(v/(1+v)).
```

A change of half trace distance at most $v$ changes $S(B|C)$ by at most $W_{\dim B}(v)$ ([Winter, Lemma 2](https://arxiv.org/abs/1507.07775)). Indeed for actual distance $`v>0`$ the positive and negative parts of the difference divided by $v$ are states. Adding the opposite corrections and dividing by $1+v$ gives the same mixture from either state. Its conditional entropy exceeds the average by between zero and the mixing entropy, by conditioning on the mixing bit. Use $|S(B|C)|\le\log b$ and monotonicity of $W_b$. Consequently if two channels give outputs at distance at most $v$ even with arbitrary references, then

```math
\left|a_n(N)-a_n(N')\right|/n\le 2W_{\dim B}(v).
\tag{3}
```

Replace one use at a time in $S(B^n)-S(RB^n)$. The marginal excluding that output stays fixed in each entropy, so each difference is a conditional entropy difference. This is the [Leung–Smith telescoping argument](https://arxiv.org/abs/0810.4931). Taking suprema preserves the estimate.

## 2. One real measurement realizes the entropy difference

For all $n$ simultaneously we construct a channel with a real algebraic isometry and a known integer $b_0$ satisfying

```math
\left|a_n/n-b_0-\max_p f_n(p)/n\right|\le 1 .
\tag{4}
```

The key is to send the copy of the letter through the **same** projection as the purification. There is no need to assume the letter is classical at the input.

Take a real purification $\phi_x$ of $`\xi_x^B\otimes\zeta_x^E`$ using a common ancillary space (vectorize the positive square root). Map $|x\rangle$ to $|\phi_x\rangle|x\rangle$, including the last register in the purifying system $H$ of dimension $h_0$. This is an isometry. Add an independent input port $K$ of dimension $k_0$, which the sender may entangle arbitrarily. Set $`h_0 k_0=DL`$ with $L$ a multiple of $h_0$ and $D$ a power of two, local notation in this section.

Partition the $DL$ basis indices of $HK$ uniformly into $D$ labeled rows of size $L$. Give each index an independent uniform sign. For choice $l$ let $M_l$ send each basis vector to its signed row vector in $Y$ of dimension $D$. With choice probabilities $w_l$,
$`\mathbb E_l M_l^\dagger M_l=I`$, so

```math
v\longmapsto \sum_l\sqrt{w_l}\,M_lv\otimes |l\rangle_B|l\rangle_E
```

is an isometry. Bob gets $Y$. The common flags cancel in the entropy difference, leaving conditional entropies under the actual outcome law. In particular $w_l$ is a reference weight, while the outcome probability on state $\rho$ is $`w_l\mathrm{Tr}(M_l\rho M_l^\dagger)`$. Ignoring $Y$ and the flags gives the two marginal mixtures defining $f_n$ for the diagonal letter law of **any** quantum input. This follows by tracing the copy in $H$.

### A second-moment estimate

Consider completely positive local maps $T_l$ on a system $C$ with output size $d_0$, with trace-preserving weighted average. Let $G$ be the weighted Gram matrix of $T_l(|i\rangle\langle j|)$ in Hilbert–Schmidt norm, indexed by ordered pairs. Suppose

```math
G\preceq c\,|I\rangle\langle I|+f I,\qquad c,f\ge0,\qquad |I\rangle=\sum_i|ii\rangle .
```

For an arbitrary state $\rho_{C^n R}$, let $Z_{\mathbf l}$ be the result of the product maps before multiplying by reference weights $`w_{\mathbf l}=\prod_i w_{l_i}`$. Write $Y$ for the retained output, trivial for $d_0=1$. Then

```math
S(R)+n\log d_0-S(RY^n|\mathbf l)
\le\log\left[d_0^n\sum_{S\subseteq[n]}c^{n-|S|} f^{|S|}
           \min\{(\dim C)^{|S|},\dim R\}\right].
\tag{5}
```

To prove this, use the relative entropy of $`\bigoplus_{\mathbf l}w_{\mathbf l} Z_{\mathbf l}`$ against $`\bigoplus_{\mathbf l}w_{\mathbf l} I/d_0^n\otimes\rho_R`$. It equals the left side plus the nonnegative divergence of actual flag probabilities from the reference weights. On nested supports,
$`D(\rho\|\sigma)\le\log\mathrm{Tr}(\rho^2\sigma^+)`$, where $+$ inverts on support and $`D(\rho\|\sigma)=\mathrm{Tr}[\rho(\log\rho-\log\sigma)]`$. This follows by scalar Jensen on eigenvalue ratios $`r_i/s_j`$ with probabilities $r_i|\langle i|j\rangle|^2$ in the respective eigenbases. The support condition here follows from the averaged marginal.

The resulting trace inside the logarithm is $`d_0^n\mathbb E_{\mathbf l}\|Z_{\mathbf l}(I\otimes(\rho_R^+)^{1/2})\|_F^2`$. Expand in matrix units on $C^n$. The quadratic form on the coefficient matrices uses $G^{\otimes n}$, hence is bounded by the tensor power of the displayed majorant (tensor products preserve positive order on positive factors). Each $|I\rangle\langle I|$ traces out that coordinate, and each identity keeps it. The term for the kept sites $S$ thus uses $\mathrm{Tr}(X^2 Z^+)$ with $`X=\rho_{C_S R}`$ and $Z=I\otimes\rho_R$. We have $X\preceq r Z$ for $`r=\min\{(\dim C)^{|S|},\dim R\}`$ by Schmidt decomposition on pure states and summation over a pure-state ensemble. In detail, for a pure state, applying $I\otimes(\rho_R^+)^{1/2}$ to its vector gives squared norm equal to the Schmidt rank. Undoing this transformation gives the claimed order bound with the pure state's own marginal, and these marginals average to $\rho_R$. Therefore $X Z^+ X\preceq rX$ by conjugating on support and squaring a positive contraction. This proves (5).

For Eve the map traces out $Y$ after $M_l$, with $C=HK$. The diagonal units all give 1. Off-diagonal units give signed collisions of two distinct coordinates, of probability
$`p_*=(L-1)/(DL-1)\le 1/D`$.
Signs kill all their pairings except identical and reversed pairs. Thus $(c,f)=(1,2/D)$ suffices, including for complex inputs. In (5) use $R=E^n$, $e=\dim E$, and bound the minimum by $(DL)^{(1-z)|S|}e^{nz}$ for $`0<z<1`$. Eve loses at most

```math
n\left[z\log e+\log(1+2L^{1-z}D^{-z})\right]
```

bits from revealing the flags. Bob gains at most $n\log D$ by subadditivity and concavity. These are the required upper estimates on arbitrary entangled inputs.

For the lower estimate take diagonal letters of law $p$ and $K^n$ independently maximally mixed. Use $C=H$, $R=B^n$ and $`T_l(X)=M_l(X\otimes I/k_0)M_l^\dagger`$. To check the Gram bound put $`P=M_l^\dagger M_l`$. The $ij,uv$ entry is

```math
k_0^{-2}\sum_{t,t'}\mathbb E[P_{it,ut'}P_{jt,vt'}].
```

Two diagonal factors contribute $I/k_0$. Equal off-diagonal pairs require $i=j,u=v$, giving $`p_* |I\rangle\langle I|`$ minus a nonnegative diagonal correction (omit equal coordinates). Reversed off-diagonal pairs require $t=t',i=v,j=u,i\ne j$, giving $`p_*/k_0`$ times the exchange on off-diagonal units, of norm at most one. Consequently $(c,f)=(1/D,2/k_0)$ suffices. Formula (5), using $h_0^{|S|}$, bounds Bob's shortfall from $S(B^n)+n\log D$ by $n\log(1+2h_0^2/L)$. Eve's conditional entropy is at most her original entropy. Choose $L$ sufficiently large, then rational $z$ sufficiently small, then $D$ sufficiently large for both errors per use to be strictly below one. Strict interval tests halt by these limits. This proves (4) with $b_0=\log D$. All choices use finite lists and real algebraic entries.

## 3. The two signal families

Let $L_w$ be the number of words and $D_w$ their total length. Fix $k,j$ as in Section 1. All asymptotic estimates in Sections 3–5 are for $j\to\infty$ at fixed test and $k$. Constants are independent of input law, blocklength and packing size. Put

```math
\gamma=2^{-32j},\quad \beta=\gamma^2/j,\quad
u=\gamma^{12},\quad \ell=\lceil 1024 j/\beta\rceil,\quad
t=u^\ell,\quad \tau=t^2,\quad
\mu=\tau h(t),\quad \epsilon_*=\gamma^4/j^2.
```

A letter contains $H$ vertices. Write $M=Hd$, $m=nH$, $N=nM$. Thus a block has $m$ vertices and $N$ ports indexed by (vertex, generator). Choose $H$ as described below.

### Local constraints and flags

Store at vertex $v$ a color for every prefix of every word including the empty prefix. The color set is $`\{0,1\}^k\times[2L_w+1]`$. Call the first part of the empty-prefix color $K_v$. Keep only local letters whose color equalities $`C_{w,v}=C_{\varnothing,v}`$ yield an allowed answer vector. Each port has a row and a column, with respective freely chosen bits $`X_i,Y_i`$ represented by signs. Each end also has a table consisting of its generator name and the following data in fixed order for that generator $s$.

| Extension | Row at $v$ | Column at $v$ |
|---|---|---|
| $w\to ws$ | $C_{ws,v}$ | $C_{w,v}$ |
| $w\to ws^{-1}$ | $C_{w,v}$ | $C_{ws^{-1},v}$ |

Matching a row to the column at $\pi_s(v)$ thus enforces the recursion for positive and inverse letters together. Enumerate the distinct tables by $b=1,\ldots,B$. For table $b$ allow a probability from

```math
\tfrac12\pm x_b,\quad \tfrac12\pm y_b,\qquad
x_b=b/[8(B+1)],\quad y_b=x_b+1/8.
```

The sets are disjoint, separated by at least $`\Delta=1/[8(B+1)]`$ and contained in $(1/4,3/4)$. The radii straddle $1/8$. A fair sign and a rational mixture of the two radii can therefore give mean $1/2$ and variance $1/64$ for **each** table, by interpolating the squared radii. The actual representative is part of the letter, denoted $a_i$ on rows and $b_i$ on columns. An arbitrary law need not use these mixtures.

Given the raw input draw independent Bernoulli flags $`A_i,R_i`$ with means $`a_i,b_i`$. Put

```math
F=(A,R),\quad w_i=1+\beta A_i,\quad r_i=1/4+R_i/2,
\quad \bar r_i=1/4+b_i/2,\quad
p_i^*=a_i/4+(a_i^2+b_i^2)/4 .
```

Given $F$, independently select rows $\Omega$ at probabilities $\tau w_i$ and columns $J$ at probabilities $r_i$. Both receivers get $F,\Omega,J$ as classical flags. The purpose of the quadratic charge is the pointwise identity for every permutation $\pi$,

```math
\sum_i(p_i^*-a_i\bar r_{\pi(i)})=\tfrac14\sum_i(a_i-b_{\pi(i)})^2.
\tag{6}
```

Write $Q_p(x)$ for the projector on $\sqrt{1-p}|0\rangle+x\sqrt p|1\rangle$. Independently flip column signs to $`V_i=Y_i B_i`$ with independent signs $B_i$ of mean $\gamma$. The emitted states average over this private randomness.

* Bob receives every $`Q_u(V_i)`$, the $K_v$, and a fixed binary linear map of the $M$ row bits of each letter, with $a=\lfloor(1-\gamma^6)M\rfloor$ output bits.
* Eve receives $`Q_u(V_j)`$ for $j\in J$ and $`Q_t(X_i)`$ for $i\in\Omega$. Use fixed pure fillers elsewhere.

All outputs are specified per letter. For entropy calculations we may couple the two families' random variables, since only their marginal states matter.

### Score

Let $\mathcal B$ be the conditional entropy of Bob's classical identifiers and linear outputs given his other registers. At fixed $F$ define

```math
L_F(J)=\frac{1}{\mu}\left\{
\mathbb E_{\Omega|F}\big[|\Omega|h(t)+|J|h(u)-S(Q_t(X_\Omega)Q_u(V_J)\mid F=f)\big]
-\big[Nh(u)-S(Q_u(V)\mid F=f)\big]\right\}
```

where $f$ is the realized flag value and the states average over the conditional law at $f$ with the indicated masks held fixed. For a vector $z$ of selection probabilities, possibly depending on $F$, write $\mathcal L(z)=\mathbb E L_F(J)$ using independent column selections given $F$ at those probabilities. A scalar denotes a constant vector. Use the score

```math
\mathcal S=\mathcal B+\mu\left[\mathcal L(r)-\gamma^2\mathbb E\sum_i(\bar r_i+\beta p_i^*)\right].
\tag{7}
```

The unadjusted $f_n$ is $`\mathcal B+\mu\mathcal L(r)+\mathbb E\sum_i[(1-\bar r_i)h(u)-\mu(1+\beta a_i)]`$ by canceling the common flags. Thus $\mathcal S-f_n$ is an expected sum of computable letter costs.

### A fixed linear map and the perfect case

Choose $M$ a sufficiently large multiple of $d$ with $1/M\le\gamma^6$. Take an $a\times M$ binary matrix such that every nonzero linear combination of rows has weight greater than $2s$, $s=\lfloor\gamma^8 M\rfloor$. Indeed for a uniformly random matrix the expected number of violations is bounded by

```math
(2^a-1)2^{-M}\sum_{i\le 2s}\binom Mi
 \le 2^{M(h(2\gamma^8)-\gamma^6)}<1 .
```

The volume bound follows by weighting each term by its Bernoulli probability at $2\gamma^8$. The last inequality follows from $h(x)\le x\log(e_{\mathrm{nat}}/x)$ with $e_{\mathrm{nat}}=\exp(1)$ and the displayed $\gamma$. Finite enumeration finds such a matrix, necessarily full row rank.

For independent uniform signs $X$ in a group of $M$, let the quantum side information be a product of $`Q_u(X_i B_i)`$ averaged over the noise. Conditional on a given linear output, $X$ is uniform on a coset of the kernel. On basis strings of weight at most $s$, the compressed side-information state is the same diagonal matrix for every coset. Indeed an off-diagonal entry involves the sign character indexed by the symmetric difference of two distinct strings, of weight between 1 and $2s$. This character averages to zero since it is outside the row space. The diagonal is the Bernoulli product law of parameter $u$. The omitted mass $`p=\Pr\{\mathrm{Bin}(M,u)>s\}`$ tends to zero since $`u<\gamma^8`$. The joint state and the product of its marginals thus have half trace distance at most $2\sqrt p$: for either state projection onto the retained subspace changes it by at most $\sqrt p$ in half trace norm, by projecting a purification and using the rank-two trace norm formula, then tracing out. The conditional entropy is at least $a-W_{2^a}(2\sqrt p)$.

Put $`G=\mu\epsilon_* M`$. Increase $M$ until $`G>128`$, $`2\sqrt p<1/2`$ and $`W_{2^a}(2\sqrt p)<G/16`$. This is effective since the latter loss divided by $M$ tends to zero. All searches with strict computable-real inequalities here and below may interleave candidates and increasing precisions. A binary entropy at rational arguments can for example be enclosed using the convergent series $2\sum_{i\ge0}z^{2i+1}/(2i+1)$ for $\ln x$, $z=(x-1)/(x+1)$, with geometric tail bound. Zero terms are defined by continuity.

If there is a perfect action on $n$ points use $H$ disjoint copies. Set all prefix colors by following that action to the root color at the destination. The second color coordinate can be fixed by greedily coloring the undirected graph of non-loop tested word edges, of degree at most $2L_w$. Choose the $K_v$ independently uniformly. All local answers are then exact. In particular an empty local alphabet rules out perfection immediately. The action matches each row $i$ to a column $\pi(i)$ of equal table. Independently per matched pair draw the **same** representative on both ends with the moments above. The joint flag law of a pair depends just on these two moments. Thus $F$ is independent of the identifiers. Independently choose the $X_i$ fair and independent and set $`Y_{\pi(i)}=X_i`$. Bob can reorder the quantum outputs back into the independent groups of row origin, so
$\mathcal B\ge n(Hk+a-G/16)$.

For a fair sign and its noisy copy the matched qubit mutual information is at least

```math
\gamma^2 h(t)\left(1-\frac{1+\ln(1/u)+2t}{\ln(1/t)}\right).
\tag{8}
```

Indeed the joint matrix separates into two blocks of diagonal entries $`(1-t)p_i,tp_{1-i}`$ for $`(p_0,p_1)=(1-u,u)`$, both with squared off-diagonal $z=\gamma^2 t(1-t)u(1-u)$. At zero off-diagonal the state is the product. The derivative of the entropy decrease in nats with respect to $z$ is $`\ln(\lambda_+/\lambda_-)/(\lambda_+-\lambda_-)`$ on each block with eigenvalues $\lambda_\pm$. It increases since $\mathrm{arctanh}(x)/x$ increases with relative eigenvalue separation. At zero, replace each denominator by the larger $(1-t)p_i$ and each numerator by the lower bound $\ln(1/t)-\ln(1/u)-2t$. Multiplying by $z$ and summing gives at least $\gamma^2 t$ times that lower bound in nats. Use $\lambda h(t)\le t(1+\ln(1/t))$ to get (8).

Given the flags, the matched pairs are independent. Only pairs with both ends selected contribute to the deficit in $L_F$, and Bob's column deficit vanishes. Conditional independence of the two flags given the letter data and (6) give
$`\mathbb E\sum_i w_i r_{\pi(i)}=\mathbb E\sum_i(\bar r_i+\beta p_i^*)`$.
The fractional loss in (8) is at most $5/\ell$ and $`w_i r_{\pi(i)}\le2`$. Therefore, with $R_0=Hk+a$,

```math
\text{perfection}\quad\Longrightarrow\quad
\mathcal S/n\ge R_0-G/8\quad\text{at some length.}
\tag{9}
```

Indeed $`10\gamma^2/\ell\le\epsilon_*/16`$.

## 4. From high score to individual sign predictions

Suppose at a length and a law

```math
\mathcal S/n\ge R_0-G.
\tag{10}
```

We show this implies an action of expected rejection at most $L_w2^{-k}+o(1)$. In particular no restriction on the length can be assumed in the estimates. We give the details because single-use hardness or a sequence of length-dependent counterexamples alone would not settle computability.

### A common record and interpolation

For a sign of bias $x$ let $d_2(x)=1-h((1-x)/2)$ and $C=d_2(\gamma)$. Direct integration of the logarithm series gives

```math
2\lambda d_2(x)=\sum_{v\ge1}\frac{x^{2v}}{v(2v-1)}
\ge x^2+x^4/6,\qquad
2\lambda C=\gamma^2+\gamma^4/6+O(\gamma^6).
\tag{11}
```

For a mixture of $Q_t(X)$ with mean sign $x$, the entropy deficit from $h(t)$ is at most $h(t)x^2$. By the eigenvalue formula it is
$`d_2(\sqrt{(1-2t)^2+4t(1-t)x^2})-d_2(1-2t)`$, convex in $x^2$ by (11), and thus below its endpoint chord. This estimate also bounds the conditional deficit given any quantum data prepared from a classical record conditionally independently of $X$, by revealing the record and using data processing.

Take a fresh independent Bernoulli subset $U$ of density $2\tau$ and $F'=(F,U,X_U)$. For a column mask drawn given $F$ with fresh coins put

```math
m_i=\mathbb E[X_i|F',J,V_J],\qquad M_J=\sum_i\mathbb E m_i^2,\qquad l_J=\mathbb E|J|/N.
```

Then

```math
\mathbb E L_F(J)\le \sum_i\mathbb E[w_i m_i^2].
\tag{12}
```

The column-only deficit on a subset is at most that on all columns, since each extra qubit adds at most $h(u)$ of entropy. Expand the conditional entropy of active row qubits by the chain rule. For row $i$ pay its activation probability $\tau w_i$. In its term reveal $V_J$ and the other active raw row bits. Conditional on activation, the other coins retain their probabilities and can be coupled to a subset of $`U\setminus\{i\}`$ by the same uniform random numbers. Include $i$ in $U$ independently as well. Revealing additional data increases the mean squared prediction, and conditional on $F,U$ the extra mask coins give no information about the input. This proves (12) using the **same** auxiliary distribution for all predictions.

Since $\mathcal B\le nR_0$, (10) gives $`\mathcal L(r)/N\ge\gamma^2 l_J-\epsilon_*`$ for the actual mask. Also $\mathcal B\ge nR_0-3\mu N$ by (12) and nonnegative charges. By separately bounding the entropy of each classical component by its length, and remembering that the linear outputs are functions of $X$, we obtain

```math
H(K|F)\ge mk-3\mu N,\qquad
\delta=1-H(X|F')/N\le\gamma^6+1/M+3\mu+2\tau=O(\gamma^6).
\tag{13}
```

For every such mask, subadditivity and the independent noise give

```math
\sum_i\mathbb E d_2(m_i)
 \le N-H(X|F',J,V_J)
 \le N\delta+C\mathbb E|J|-\big[\mathbb E|J|-H(V_J|F',J)\big].
\tag{14}
```

Indeed $H(V_J|X,F',J)\ge(1-C)\mathbb E|J|$ by revealing $Y$. Thus $`M_J/N\le \gamma^2 l_J+O(\gamma^4)`$, and the same holds for $\mathbb E L_F(J)/N$ by $\beta\le\gamma^2$.

At fixed $F$, $L_F$ is supermodular as a function of the column set. This is strong subadditivity on a common state with row qubits always kept for fixed $\Omega$, then averaging. Consequently $\mathcal L$ is convex between coordinatewise comparable vectors: the multilinear extension has zero diagonal second derivatives and nonnegative mixed second derivatives, by the four-set inequality. Comparability may be checked separately at each flag. Hence

```math
\gamma^2\mathbb E\sum_i z_i/N+C_0\gamma^4-\mathcal L(z)/N
```

is nonnegative for a fixed large absolute $C_0$, concave along those segments, and $O(\gamma^4)$ at $r$. Write $r$ as the mixture of constant $1/8$ with weight $1/8$ and $(r-1/64)/(7/8)$ with the rest. The latter is coordinatewise between $1/8$ and 1. The residual at $1/8$ is therefore $O(\gamma^4)$. Every constant $q\in[0,1]$ enters a mixture giving $1/8$ with weight $1/8$ and other endpoint $(1-q)/7$. By (12)–(14), for independent Bernoulli columns of density $q$,

```math
M_J/N=q\gamma^2+O(\gamma^4),\qquad
N-H(V|F')=O(N\gamma^4).
\tag{15}
```

The second bound retains the bracket in (14) at $q=1$.

### Extracting a nearly linear prediction

Independently sample row and column sets $S,T$ at scalar densities $s,q$. Write

```math
G_c(s,q)=N(s+q)-H(X_S,V_T|F',S,T),\qquad
M_c(s,q)=\sum_i\mathbb E\big[\mathbb E(X_i|F',S,T,X_{S\setminus\{i\}},V_T)^2\big].
```

All mask expectations are finite polynomials: conditional on a mask, the posterior is independent of its sampling density. Differentiation in $s$ sums inclusion-minus-exclusion differences. Thus $`\partial_sG_c`$ sums one-bit deficits with exactly the conditioning in $M_c$, so $`2\lambda\partial_sG_c\ge M_c`$. The second derivative sums, over ordered pairs of distinct rows, their conditional mutual informations given the record omitting both. The column version is identical for $V$. In particular $G_c$ is separately convex. The endpoint bounds from (13)–(15) are
$0\le G_c(0,q)\le O(N\gamma^4)$ and $G_c(1,q)\le N(\delta+qC)$.
The tangent at zero and the secant joining the endpoints give

```math
G_c(s,q)/N=sqC+O(\gamma^4).
```

For $s\le1/2$ use monotonicity of mean squared prediction under more observations, then bound $`\partial_sG_c`$ by the secant to 1. This yields

```math
M_c(s,q)/N=q\gamma^2+O(\gamma^4).
\tag{16}
```

Now draw $s,q$ independently uniformly on $[\rho,2\rho]$, $\rho=\gamma^{1/8}$. Put $`Z=(F',S,T,X_S,V_T)`$. The densities themselves need not be recorded. Given $Z$ form the covariance matrices $A,B$ of $X,Y$ and cross covariance $L$ (rows of $L$ correspond to $X$), setting read coordinates to zero. With $\mathrm{off}$ deleting the diagonal we claim

```math
\frac{\mathbb E\|\mathrm{off}\,A\|_F^2}N=O(\gamma^4/\rho^2),\qquad
\frac{\mathbb E\|\mathrm{off}\,B\|_F^2}N=O(1/\rho^2),\qquad
\frac{\mathbb E\|L\|_F^2}N\ge 1-O(\rho).
\tag{17}
```

Indeed, secants of length $\rho$ outside the averaging interval bound the difference of endpoint derivatives of $G_c$ by $O(N\gamma^4/\rho)$ in each variable, as the linear part cancels. Divide by $\rho$ for the average second derivative. Squared covariance of signs is bounded by $2\lambda$ times mutual information by Pinsker's inequality applied to the product of the marginals. Restricting to both sites unread only introduces a factor at most one. On unread distinct columns the conditional covariance of the noisy signs is $\gamma^2$ times the raw covariance. This proves the first two bounds.

Revealing a binary sign increases the squared prediction in expectation by the squared conditional covariance divided by its conditional variance, since regression on a sign is affine. Thus at fixed densities, with $`b'_j=\mathbb E[Y_j|Z]`$,

```math
\mathbb E\sum_{i\notin S,j\notin T}
 \frac{L_{ij}^2}{1-\gamma^2 (b'_j)^2}
 =\frac{(1-s)(1-q)}{\gamma^2}\partial_q M_c(s,q).
```

The factors are the probabilities of omitting the two tested sites. The derivative is nonnegative. Integrating over $q$ and using (16) gives a normalized lower bound $(1-\gamma^2)(1-2\rho)^2(1-O(\gamma^2/\rho))$ for $`\mathbb E\|L\|_F^2/N`$. This proves (17).

For clarity, truncate only after the covariance estimates. Let $P,Q$ be the spectral projections of $A,B$ below or at $1+\rho,\gamma^{-1/2}$ respectively, and put $L'=PLQ$. Positivity of the full covariance gives $L=A^{1/2}JB^{1/2}$ for a contraction $J$ by Cauchy–Schwarz on supports. On an eigenvector of $A$ of eigenvalue $`z>1+\rho`$ the off-diagonal part has norm at least $z-1$ when applied to that vector, since diagonal entries are at most one. Hence

```math
\|(I-P)L\|_F^2\le \|(I-P)A\|_F\|B\|_F
\le (1+1/\rho)\|\mathrm{off}\,A\|_F\|B\|_F .
```

Also $`\|PL(I-Q)\|_F^2\le(1+\rho)\sqrt\gamma\,\|B\|_F^2`$ by summing discarded eigenvalues. From (17) the expected losses divided by $N$ are $O(\gamma^2/\rho^3)$ and $O(\sqrt\gamma/\rho^2)$, both $O(\rho)$. Thus

```math
\mathbb E\|L'\|_F^2\ge N(1-O(\rho)),\qquad \|L'\|_{\mathrm{op}}^2\le 2/\sqrt\gamma .
```

Predict unread $Y$ by $`(L')^{\mathsf T}(X-\mathbb E[X|Z])`$. Its cross term with the target is $`\|L'\|_F^2`$ conditionally and its second moment at most $`(1+\rho)\|L'\|_F^2`$, giving expected total squared error $O(N\rho)$. Read coordinates are zero for this calculation.

### From a linear form to a signed row

The mean entropy deficit of the unread row string given $Z$ is at most $Nz_0$, $z_0=\delta+2\rho C$. The read rows cost at most their own length, removed from the comparison, and the noisy columns cost at most $C$ bits each. Couple the unread rows to conditionally independent fair signs $`X^*`$ given $Z$. In successive order, maximally couple each original bit given its original prefix to a fresh fair bit, then draw all remaining variables given the original string and record. A bit of bias $b$ costs $|b|/2$ in mismatch probability. By (11), the chain rule and Cauchy–Schwarz the expected number of mismatches is $O(N\sqrt{z_0})$, and the expected sum of squared unread biases is $O(Nz_0)$. By the operator norm bound, replacing the centered predictor by $`(L')^{\mathsf T}X^*`$ still gives total error $O(N\rho)$, since $\gamma^{-1/2}\sqrt{z_0}=O(\rho)$.

For each unread column let $h_j$ be its conditional squared error under this predictor. The best linear predictor $`f=\sum c_i X_i^*`$ without constant has $`c_i=\mathbb E[X_i^*Y_j|Z]`$, $`s_f=\sum c_i^2\in[1-h_j,1]`$, and coefficient distance at most $\sqrt{h_j}$ from column $j$ of $L'$. Independence gives
$`\mathbb E[f^4|Z]=3s_f^2-2\sum c_i^4`$ and $\mathbb E[f^6|Z]\le15$ by pairing the six indices. As $Y_j^2=1$, Cauchy–Schwarz on $`f^2(f-Y_j)(f+Y_j)`$ gives $`\mathbb E[f^4|Z]-s_f\le 6\sqrt{h_j}`$. Thus if $h_j\le10^{-4}$ then $`\max_i c_i^2\ge\sum c_i^4\ge1-8\sqrt{h_j}`$. Taking the largest coefficient and its sign predicts $Y_j$ with error probability at most $4\sqrt{h_j}$. This entry of $L'$ has magnitude at least $1/2$, so each row is chosen at most $8/\sqrt\gamma$ times.

Discard the read columns and those above the error threshold. Ties use a fixed order. The assignment of remaining columns to unread signed rows is a function of $Z$. Replacing $`X^*`$ back by $X$ costs at most the multiplicity bound times the expected mismatches. Markov and Cauchy–Schwarz now give

```math
\mathbb E[\#\text{discarded}+\#\text{wrong signs}]/N
=O(\sqrt\rho).
\tag{18}
```

Here and below a wrong sign means $`Y_j\ne \sigma_j X_i`$ on an assigned edge. The assignment has no access to the fresh physical mask $J$ or the unread noise.

## 5. Forcing one permutation per generator

### Repeated matches cost fourth-order information

Use only the actual mask $J$ in this step. Abbreviate $l=l_J$. From (10), (12) and the nonnegativity of $`p_i^*`$,

```math
M_J/N\ge\gamma^2 l-O(\gamma^4/j).
\tag{19}
```

For each $i$ let $m'_i$ be the conditional mean of $X_i$ given
$`(F',J,S,T,X_{S\setminus\{i\}},V_{J\cup T})`$.
Then

```math
\sum_i\mathbb E[(m'_i)^2]/N\le
\frac{2\lambda}{1-2\rho}\,[\delta+C(l+2\rho)]
\le\gamma^2(l+O(\rho)).
\tag{20}
```

Indeed use the row derivative of
$`Ns+\mathbb E|J\cup T|-H(X_S,V_{J\cup T}|F',J,S,T)`$
at fixed densities. It is convex in $s$ by the same second derivative formula, nonnegative in value, and at 1 bounded by $N\delta+C\mathbb E|J\cup T|$ by revealing $Y$. Use the secant to 1, (11), and then average over the densities. The smaller prediction is the conditional expectation of the richer one. Thus their mean squared distance is the difference of second moments, and (19)–(20) give

```math
\sum_i\mathbb E |(m'_i)^2-m_i^2|/N=O(\gamma^2\sqrt\rho).
\tag{21}
```

Let $I_J$ consist of the rows hit by retained columns of $J$ under (18). At row $i$ let $k_i$ count these columns and $Z_i'$ sum their signed $V$ values. This sum vanishes on $i\in S$, and otherwise is available to the predictor $m'_i$. Hence $`\mathbb E m'_i Z'_i=\mathbb E X_i Z'_i`$. Independence of unread noise gives

```math
\sum_i\mathbb E X_i Z'_i\ge \gamma N(l-O(\sqrt\rho)),\qquad
\sum_i\mathbb E[(Z'_i)^2]\le\mathbb E\sum_i [k_i+\gamma^2 k_i(k_i-1)]
\le N(l+8\gamma^{3/2}).
```

For the first inequality each sign error subtracts twice its weight and discarded columns cost once. For the second the cross terms have magnitude at most $\gamma^2$ conditional on the raw data and record. Expand the nonnegative squares $`(m'_i-\gamma Z'_i)^2`$ on hit rows and use (21). This proves
$`\sum_i\mathbb E[1_{i\in I_J}m_i^2]\ge N\gamma^2(l-O(\sqrt\rho))`$.
On those rows use $`m_i^4\ge 2\gamma^2m_i^2-\gamma^4`$, using zero on other rows as a lower bound. Substitution into (11) and (14) yields

```math
M_J/N\le\gamma^2l-\frac{\gamma^4}{6}\left(l-\mathbb E|I_J|/N\right)
           + O(\gamma^4\sqrt\rho+\gamma^6).
\tag{22}
```

In particular the remainder is $o(\gamma^4/j)$. Keeping only the quadratic term in (11) would lose this precision.

By (19) and (22) the expected deficiency $\mathbb E(|J|-|I_J|)$ is $O(N/j)$. Conditional on $Z$, designate one primary retained column at each occupied row of the **whole** assignment. Each extra column contributes at least one to this deficiency when it and the primary are sampled, an event of probability at least $1/16$ since $J$ uses fresh independent coins given $F$. These contributions can be summed even if some have the same primary. Thus the expected number of extras is $O(N/j)$. Retain the primary edges and fill unmatched places in index order. This gives a permutation $\pi_Z$ from rows to columns with signs $\sigma_i$, and a set of primary rows $\mathcal G$, all determined by $Z$, satisfying

```math
\mathbb E\big[|\mathcal G^c|+\#\{i\in\mathcal G:X_i\ne\sigma_iY_{\pi_Z(i)}\}\big]/N=O(1/j).
\tag{23}
```

Only the primary rows are used for prediction.

### Removing the bias from the flags

Set $`W_i=1_{i\in\mathcal G}\sigma_i V_{\pi_Z(i)}1_{\pi_Z(i)\in J}`$. This is again available to $m'_i$ since it vanishes on read rows. By (23),
$`\sum_i\mathbb E m'_i W_i=\sum_i\mathbb E X_i W_i\ge N\gamma(l-O(1/j))`$
and $`\sum_i\mathbb E W_i^2\le Nl`$. Equation (20) gives
$`\sum_i\mathbb E[(m'_i-\gamma W_i)^2]=o(N\gamma^2)`$.
Compare squares by Cauchy–Schwarz and use conditional Jensen since $A_i$ is known to the smaller predictor. It follows that

```math
\sum_i\mathbb E A_i m_i^2
 \le\sum_i\mathbb E A_i(m'_i)^2
 \le\gamma^2\mathbb E\sum_i A_i r_{\pi_Z(i)}+o(N\gamma^2).
```

Combining (12) and (22) and dropping the nonpositive deficiency term gives

```math
\mathcal L(r)\le N\gamma^2 l+\beta\gamma^2\,\mathbb E\sum_i A_i r_{\pi_Z(i)}
+o(N\beta\gamma^2).
\tag{24}
```

We justify changing the flags to their means despite adaptive matching. By (13) and the cost of revealing the extra masks' contents,
$H(X|Z)\ge N-o(N)$. By (23) the entropy of the sign-error string is $o(N)$ by subadditivity and concavity of $h$. Thus $H(Y|Z)\ge N-o(N)$ as well.

For each $i$ flip just $A_i$ in $Z$, keeping all else fixed, and recompute the rule. The joint law with the raw data changes by a density ratio bounded by 3, since all flag probabilities are in $(1/4,3/4)$ and the auxiliary masks and noises use independent seeds. At row $i$ the old and flipped signed predictions therefore have summed error probabilities over $i$ of $o(N)$, counting arbitrary completions as possible errors. Whenever the destination changes, draw an arrow from the old column to the new one. These arrows, including their relative signs, are known given $Z$ and have distinct sources. The signed target predicts the source with error probability bounded by the sum of the two prediction errors. Let $D_i$ record this error, zero for unchanged destinations. Then $`\sum_i H(D_i)=o(N)`$.

Expand $H(Y|Z)$ in a uniformly random order independent of all records. For each arrow the target comes first with probability $1/2$. In that case the source costs at most the conditional entropy of $D_i$ given the record, otherwise at most one bit. Averaging gives
$`H(Y|Z)\le N-\mathbb E[\#\text{changed}]/2+o(N)`$.
Hence only $o(N)$ destinations change in expectation. Conditional on the raw input and all other coins, the covariance of $A_i$ with $`r_{\pi_Z(i)}`$ is $`a_i(1-a_i)`$ times the difference of the two possible destination weights. Its magnitude is bounded by the indicator of a change. Thus in the sum in (24) one can replace $A_i$ by $a_i$ at cost $o(N)$. Reindex by columns and apply the same argument to the inverse signed permutation, flipping $R_j$ and using $H(X|Z)$, now with bounded weights $`a_{\pi_Z^{-1}(j)}`$ fixed by the raw input and the choice of source. This proves

```math
\mathbb E\sum_i A_i r_{\pi_Z(i)}
=\mathbb E\sum_i a_i\bar r_{\pi_Z(i)}+o(N).
```

By (6), (7), (10), (24) and $\mathcal B\le nR_0$,

```math
\mathbb E\sum_i(a_i-b_{\pi_Z(i)})^2/N
\le 4\epsilon_*/(\beta\gamma^2)+o(1)=o(1).
```

For fixed test and $k$ the separation $\Delta$ is fixed. Hence the expected fraction of unequal tables is $o(1)$. Delete matches of distinct generator names and complete within each name by index order. Only already bad pairs are changed. This produces $d$ permutations of the $m$ vertices depending on $Z$ alone.

### Word consistency and false coincidences

For a uniform root, each step of a fixed word still has uniform starting vertex conditional on the raw data and the recovered action. Inverse letters traverse the positive edges backwards. A union bound over the words bounds the probability of any bad table on these paths by $dD_w$ times the mean fraction of bad pairs, hence $o(1)$. Along good edges the rows and columns of the table in Section 3 imply recursively $`C_{w,v}=C_{\varnothing,\pi_w(v)}`$.

From (13), $mk-H(K|Z)\le N(3\mu+2\tau+4\rho)=o(m)$ because the masks alone are independent and revealing contents costs at most their expected lengths. For each fixed $Z$ and word, consider directed non-loop pairs $(v,\pi_w(v))$. The sum of their two-identifier entropy deficits from $2k$ is at most twice the full chain deficit from $mk$. In a fixed chain order, conditioning on fewer predecessors increases entropy and each vertex occurs at most twice. By Pinsker relative to the uniform product and Cauchy–Schwarz, the probability at a uniform root of a non-loop with equal identifiers is at most $2^{-k}+o(1)$ after averaging over $Z$. Loops with correct paths always have equal full colors. Thus the expected rejection is at most

```math
L_w2^{-k}+o(1).
\tag{25}
```

Some finite action has rejection at most that expectation. If the infimum is positive, fix $k$ so the first term is below half that infimum. For all sufficiently large $j$, **no** length or law can then satisfy (10). The algorithm need not know this $k$ or the onset of the estimate.

### Implementing the costs and numeric gap

Compute a rational $c_x$ differing by at most one from the per-letter adjustment $\mathcal S-f_n$ specified after (7), by summing its terms on that letter. Choose an integer $`b>\max_x |c_x|`$. Append to Bob, independently given $x$, either a pure flag or a maximally mixed state of dimension $2^{2b}$ on an orthogonal sector, the latter with probability $(b+c_x)/(2b)$. The added entropy is the average sum of $b+c_x$ plus the conditional entropy of the sector bits given Bob's old systems. That entropy is between zero and $n$ even for correlated letters. Thus the new entropy difference lies between $\mathcal S+n(b-1)$ and $\mathcal S+n(b+2)$.

Apply (4) and put $`R_*=R_0+b+b_0`$. For the resulting real algebraic channel $N_0$ the implications proved are

```math
\begin{array}{ll}
\text{perfect action} & Q(N_0)\ge R_*-G/8-2\quad\text{for every }k,j,\\
\text{positive rejection infimum} & Q(N_0)\le R_*-G+3\quad\text{for some }k,j.
\end{array}
\tag{26}
```

The second implication takes a supremum over lengths only after bounding each length. If the local constraints admit no color assignment even at one vertex, perfection is already excluded. All entries used for state preparation are real algebraic. Size and runtime are unrestricted but finite for each parameter pair.

## 6. A self-adjoint orthogonal mixture with a nearly silent reverse direction

This reduction works for any channel $N_0$ with a supplied real algebraic isometry, input dimension $a$ and output dimension $b$. It approximates **all** normalized block maxima to any prescribed positive tolerance. The use of an input subspace and randomization of its complement is related to [Rosgen's random-unitary simulation](https://arxiv.org/abs/0804.1936). Here the reverse map is included explicitly, so we must bound what it can do with arbitrary side information.

First approximate the isometry by a rational real isometry $V$ of the same size. Complete the original to an orthogonal matrix by real algebraic Gram–Schmidt. It factors into reflections by successively reflecting columns into coordinate vectors while fixing previous ones (skip equal vectors). Replace each nonzero reflection normal by a nearby nonzero rational vector in $I-2vv^{\mathsf T}/(v^{\mathsf T}v)$. This preserves exact orthogonality. The operator norm error is bounded by the Frobenius error, computably arbitrarily small. With a reference, the vector error bounds half trace distance on pure outputs and tracing out systems cannot increase it. By (3) choose this step to cost less than $1/3$ per use. Call the resulting channel $N$.

Pad the environment dimension to $e$ by zeros. Choose $D$ the least power of two at least $a+be$. Split both input and output into $P\oplus R$ of dimensions $a,r=D-a$, where $R$ contains $B\otimes\mathbb R^e$ in the chosen real basis (all maps act on the complexified spaces). Take $e$ large enough that $`r>a`$. Postcompose $V$ by $I_B\otimes U$ with $U$ a uniform signed permutation on $e$ coordinates and embed into $R$. Denote this isometry by $V_z$, its range projector by $P_z$, and $`C_z=I_R-P_z`$. Averaging signs and then permutations gives

```math
F(X)=\mathbb E_z V_z X V_z^{\mathsf T}
=N(X)\otimes I_e/e\ \text{in }R,\qquad
\mathbb E P_z=F(I_P)\preceq (a/e)I_R .
\tag{27}
```

For each $z$, complete $V_z$ by a rational orthonormal basis matrix $L_z$ of the remaining columns using the same reflection construction with exact rational columns. Choose a uniform signed permutation $U'$ of size $r-a$ and independent fair signs $\eta,\nu$. The following matrix is orthogonal since it exchanges $P$ and the range of $V_z$ and acts orthogonally on the rest:

```math
O=\begin{pmatrix}
0&\nu V_z^{\mathsf T}\\
\eta V_z&L_zU'L_z^{\mathsf T}
\end{pmatrix}.
```

Its law is invariant under transposition. Averaging the conjugations kills all cross terms by the independent signs and gives a self-adjoint channel

```math
T_0(X)= F^\dagger(X_{RR})\ \oplus\
 \left[F(X_{PP})+\mathbb E_z\frac{C_z}{r-a}\,\mathrm{Tr}(C_z X_{RR})\right].
\tag{28}
```

In this equation $F^\dagger$ is the adjoint linear map, not a complementary channel. The ensemble is explicitly finite with rational weights.

Compare (28) with $T_{\mathrm{ref}}$ which also deletes cross terms, agrees on $P$ and replaces the $R$ input by $I_R/r$ in the $R$ output. We claim $`a_n(T_{\mathrm{ref}})=a_n(N)`$ for every $n$. Restricting to $P^n$ gives the lower bound, since appending an independent state preserves coherent information. For the upper bound, purify with a reference $A'$ and condition on the input sector pattern before transmission. Without conditioning the output is a mixture and $-S(A'|\text{output})$ is convex by strong subadditivity. With $s$ active positions the other outputs are independent, and the state on $A'$ and the active inputs may be mixed. Decompose it into pure states and apply the same convexity again. Each pure component gives at most $a_s(N)$, bounded by $a_n(N)$ by appending pure inputs, with $a_0=0$. This proves the claim including possible entanglement with discarded inputs.

For any normalized state on $R$ and a reference, the first output block of (28) has mass $p\le a/e$ by (27). In the second block replace $C_z/(r-a)$ by $I_R/r$, at half trace cost at most $a/r$ since the conditional reference matrices are positive with total trace at most one. The remaining difference from the reference replacement is moving a positive reference substate of mass $p$ from the first block into the second, costing $p$. By the sector decomposition the same bound holds on the full input, so (3) costs at most $2W_D(a/e+a/r)$ per use. This tends to zero since $D=O(e)$ at fixed $a,b$. Require it below $1/3$.

Finally mix $T_0$ with the completely depolarizing channel $\mathcal D_D$ with positive rational probability $\omega$ satisfying $`2W_D(\omega)<1/3`$. The latter channel is itself the uniform signed permutation twirl. The resulting $T$ has $J_T\succeq\omega I/D$, is self-adjoint, and

```math
\sup_n |a_n(T)-a_n(N_0)|/n<1,\qquad |Q(T)-Q(N_0)|<1.
\tag{29}
```

Any smaller tolerance follows by budgeting three smaller errors.

To see (1), $`\|J_F\|_F=\|J_N\|_F/\sqrt e\le a/\sqrt e`$ by positivity and trace $a$. Its adjoint has the same Frobenius norm by rearranging matrix entries. The remaining term of (28) has Choi matrix averaging $`C_z^{\mathsf T}\otimes C_z/(r-a)`$ on $R\otimes R$. Each such matrix is at Frobenius distance $\sqrt{2a/r}$ from $`I_R\otimes I_R/r`$ since both have norm one and inner product $(r-a)/r$. The latter matrix extended by zero is at distance $\sqrt{2a/D}$ from $I_{D^2}/D$. Hence

```math
\|J_T-I_{D^2}/D\|_F\le
 2a/\sqrt e+\sqrt{2a/r}+\sqrt{2a/D}.
\tag{30}
```

Mixing with $\mathcal D_D$ only contracts this distance. For $be\ge a$, $D\le4be$ and $D/r\le2$, so the right hand side times $\sqrt D$ is at most $4a\sqrt b+2\sqrt a+\sqrt{2a}$. Increase $e$ until the continuity test holds and $w(D)$ strictly exceeds the square of this constant. The search terminates even if $w$ is nonmonotone with no supplied rate of divergence. No part of this construction queries capacity.

## 7. Decision procedure, upper estimate and scope

**Contradiction.** Suppose an estimator on the promised matrices always halts with error at most one. Given a program, build the test in Section 1. Interleave simulation of the program with enumeration of all $k,j$ above. An empty local alphabet certifies nonhalting. Otherwise use (26) and (29), and compute a rational threshold within one of $`R_*-G/2`$. If the estimator returns below this threshold for any pair, declare nonhalting. A halting program is accepted by its simulation. No halting program can be declared nonhalting: its estimate is at least $`R_*-G/8-4`$. In the nonhalting case some estimate is at most $`R_*-G+5`$, so the search detects it. Both comparisons are strict because $`G>128`$. This would decide halting. The channels are given by actual rational Choi matrices obtainable by finite sums, with no reliance on succinct input. The contradiction proves the stated result and answers PC-247.

**Proof of (2).** For an input purification with reference $A'$, $I_c\le S(A')$ by the triangle inequality for entropy, so $2I_c\le I(A':B)$. At $n$ uses, the chain rule and nonnegativity of mutual information give

```math
I(A':B^n)\le\sum_i I(A'B_{<i}:B_i)
 \le\sum_i I(A'A_{\ne i}:B_i),
```

where in the last expression only input $i$ has been transmitted. Processing the other inputs to retain just the preceding outputs proves the second inequality. Thus it suffices to bound the single-use mutual information with a purifying reference.

Put $K=J_T-I/D$ and express the input purification as $(L\otimes I)\sum_i|ii\rangle$ with $\mathrm{Tr}(L^\dagger L)=1$. The joint output is $\sigma+\Delta$ where $\sigma=LL^\dagger\otimes I/D$ and $\Delta=(L\otimes I)K(L^\dagger\otimes I)$. Relative entropy to $\sigma$ upper bounds the mutual information by the additional nonnegative divergence of the output from $I/D$. By the spectral Jensen bound of Section 2 it is at most

```math
\log(1+\mathrm{Tr}(\Delta^2\sigma^+))\le
\log(1+D\|K\|_F^2).
```

Indeed the cross terms vanish by support inclusion and $\mathrm{Tr}\Delta=0$. The quadratic term equals
$`D\mathrm{Tr}[K(L^\dagger L\otimes I)K(P\otimes I)]`$
with $P=L^\dagger(LL^\dagger)^+L$ a projection. Both inserted factors are positive contractions. This proves (2). In particular the midpoint of the interval in (2), computed to rational precision, gives an explicit approximation with error at most $\tfrac14\log(1+\kappa)+\varepsilon$ for any rational rounding allowance $`\varepsilon>0`$.

**Computability consequences.** Each $a_n/n$ is uniformly computable. Use a purifying space of dimension $(\dim A)^n$, grid the real and imaginary coordinates of a unit vector and normalize nonzero grid points. With $s$ real coordinates and mesh $\delta$ the norm approximation error is at most $2\sqrt{s}\delta$ by rounding and normalization for sufficiently fine mesh. Half trace distance after the channel is bounded by this error. Apply the continuity estimate to $-S(R|B^n)$ with small system $R$, then isolate the algebraic output eigenvalues and enclose their entropy terms (at zero use the continuous limit). Thus $Q$ is uniformly lower semicomputable by taking running maxima of certified lower bounds. A halting oracle decides whether some block exceeds a rational threshold and consequently permits bisection. Conversely the search above uses only accuracy-one estimates to decide halting, even on (1). In particular no total computable cutoff on those promised inputs can always put the best block through that cutoff within one of capacity. Such a cutoff would give a rational estimate by computing the finite maximum to error $1/4$ and adding $1/2$.

**Comparison with the proposal.** [Leditzky–Leung–Smith on dephrasure](https://doi.org/10.1103/PhysRevLett.121.160501) show superadditivity already for two uses. [Cubitt et al.](https://doi.org/10.1038/ncomms7739) force arbitrarily long waits to witness positivity as the channel varies. Neither fact excludes an input- and accuracy-dependent stopping rule. [Bhattacharyya–Mehta–Zhao, v3](https://arxiv.org/abs/2601.22471v3) establish circuit-input QMA-hardness and undecidability for a restricted assisted zero-error task. The thresholds here move with the program. This proof decides neither their fixed-threshold promise conjecture nor whether a single fixed channel has noncomputable capacity.

The Commons suggestion about mixtures has two distinct readings. A [degradable channel](https://arxiv.org/abs/quant-ph/0311131) admits a map from Bob to Eve, so the total correlation $`\sum_i S(B_i)-S(B^n)`$ cannot increase on passing to $E^n$ by data processing for relative entropy to the product of marginals. Hence $`a_n\le n a_1`$ with equality by products, giving cutoff one. In contrast, **a mixture of degradable channels without a revealed mixture label** includes every example in (1), since each orthogonal conjugation is unitary and degradable. A label at the receiver changes the problem. [Approximate degradability bounds](https://doi.org/10.1109/TIT.2017.2754268) and [low-noise estimates](https://arxiv.org/abs/1705.04335) remain useful within their error regimes. The hard instances exploit a special input subspace of a growing system. Their small Frobenius distance from depolarization gives no near-identity guarantee.

## 8. Verification scope

Run `python3 -I -B -S verify_all.py` in the directory containing the three files. The program uses exact rational and integer arithmetic on finite instances. It checks the two measurement Gram bounds, a distance-code example, the common flag moments and pointwise charge identity, the sampling derivative for correlated signs, the repeated-match penalty on four ports, the orthogonal embedding including its adjoint and normalization, and the separation of numeric thresholds. Deliberate corruptions must fail. These checks do not decide an asymptotic limit, prove the external undecidability theorem, or constitute machine verification of the mathematical proof. The Commons listing identifies a Lean checker. No formal checker acceptance is asserted here.

